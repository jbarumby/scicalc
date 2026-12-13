"""Checkpointed Arb replay of all assembled V182 panels, without attached code."""

import argparse
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
import multiprocessing
from pathlib import Path
from zipfile import ZipFile

from flint import acb, arb, arb_mat, ctx

from NUMERIA_P93V183.audit import reconstruct_partition
from NUMERIA_P93V183.beta import historical_beta
from NUMERIA_P93V88.gram import matrix_bounds
from .recompute_increment import (
    ARCHIVE_SHA, BITS, GEO_SHA, GRAM_SHA, HI, J_SHA, LO, NODES_SHA, ORDER, PRIMES, RANK,
    RESPONSES, authentic, ball, basis_records, check, compare, envelope, evaluated_bessels,
    lattice, parse, samples,
)


BANDS = (0, 500, 1000, 2000, 3000, 4000, 4250, 4500)
FINAL_SUM_SHA = '9195df2f6f447111cb6a128a98a89b8e60833c2b30d64ac137a4056c8bf36f3e'
NRECIP = 64
CHECKPOINT_EVERY = 12
NEW = HI-LO
OLD = LO+RANK
_GLOBAL = None


def panel_schedule():
    cut = sorted({*(F(i,4) for i in range(65)), *range(16,4500,16), *BANDS})
    panels = []
    for left, right in zip(cut, cut[1:]):
        band = next(i for i,(x,y) in enumerate(zip(BANDS,BANDS[1:])) if x <= left < right <= y)
        panels.append((left,right,band))
    check(len(panels)==349, 'complete GL144 schedule')
    return panels


def archive_diagonals(path, panel_ids):
    authentic(path, ARCHIVE_SHA)
    with ZipFile(path) as z:
        raw = z.read('final/sum-CD.json.gz')
    check(sha256(raw).hexdigest()==FINAL_SUM_SHA, 'pinned V182 cumulative sum')
    record = parse(gzip.decompress(raw))
    check(record['schema']=='NUMERIA.P93V182.CD_SUM.1' and record['panels']==panel_ids
          and record['coordinates']=='diag(R,I); C=R^T B; D unchanged'
          and record['head650_release'] is False, 'exact archived cumulative geometry')
    return [record['blocks'][f'{p}_D'] for p in (0,1)]


def spin_moments(points, atoms, weights):
    """Precompute Arb moments for 384 atoms, with uniform geometric errors."""
    groups = []
    for first in range(0,len(points),128):
        local = points[first:first+128]
        center = (min(local)+max(local))/2
        distance = center-4500
        radius = max(abs(t-center) for t in local)
        check(len(local)==128 and 0<radius<distance, 'all regular panels separated from source')
        q = radius/distance
        debit = ball(q**NRECIP/(distance*(1-q)))
        powers = []
        for t in local:
            z, row = ball(center-t), [arb(1)]
            for _ in range(1,NRECIP):
                row.append(row[-1]*z)
            powers.append(row)
        columns = arb_mat(powers)
        moments = []
        for component in (1,2):
            chunk = arb_mat(4,128,[weights[4*(first//128)+j,first+i]*atoms[first+i][component]
                                   for j in range(4) for i in range(128)])
            product = chunk*columns
            errors = [(debit*sum((abs(chunk[j,i]) for i in range(128)),arb(0))).upper() for j in range(4)]
            moments.append([(product.tolist()[j],arb(0,errors[j])) for j in range(4)])
        groups.append((ball(center),moments))
    return groups


def horner_series(inv, coefficients, error):
    running = arb(0)
    for coef in reversed(coefficients):
        running = running*inv+coef
    return running*inv+error


def fast_response(a, t, groups, errors, inverse, new_norm, old_norm, j_out, pi):
    b,e = evaluated_bessels(a*t)
    low,high = b[2*LO-1]+e,b[2*LO]+e
    scale = a*a*t/pi
    raw = ([],[])
    for center,(first,second) in groups:
        minus,plus = 1/(center-t),1/(center+t)
        for (c,er),(s,es) in zip(first,second,strict=True):
            difference = -high*horner_series(minus,c,er)+low*horner_series(minus,s,es)
            reflection = high*horner_series(plus,c,er)+low*horner_series(plus,s,es)
            raw[0].append(scale*(difference+reflection))
            raw[1].append(scale*(difference-reflection))
    values, history = [],[]
    for p in (0,1):
        u = inverse[p]*arb_mat(RANK,1,[x+er for (x,er) in zip(raw[p],errors,strict=True)])
        v = j_out[p]*u
        values.append([new_norm[n-2*LO]*(b[n]+e)-v[i,0]
                       for i,n in enumerate(range(2*LO+p,2*HI,2))])
        if old_norm is not None:
            history.append([old_norm[n]*(b[n]+e) for n in range(p,2*LO,2)]+list(u.entries()))
    return values,history


def pack_lattice(matrix):
    rows = []
    scale = arb((1,BITS))
    for i in range(matrix.nrows()):
        row = []
        for j in range(matrix.ncols()):
            x = matrix[i,j]*scale
            low,high = x.lower().floor().unique_fmpz(),x.upper().ceil().unique_fmpz()
            row.append([str(low),str(high)])
        rows.append(row)
    return rows


def get_matrix(record, rows, cols):
    check(len(record)==rows and all(len(r)==cols for r in record), 'checkpoint matrix shape')
    return arb_mat([[lattice(x) for x in row] for row in record])


def write_state(path, context, done, diagonal, mixed):
    data = {'schema':'NUMERIA.P93V185B.WORKER_ACCUMULATOR.1','context':context,'panels':done,
            'D':[pack_lattice(x) for x in diagonal],
            'B':[pack_lattice(x) for x in mixed] if mixed is not None else None}
    body = json.dumps(data,separators=(',',':'),allow_nan=False).encode()
    digest = sha256(body).hexdigest().encode()
    temp = path.with_suffix('.tmp')
    temp.write_bytes(gzip.compress(digest+b'\n'+body,compresslevel=3,mtime=0))
    temp.replace(path)


def read_state(path, context, plan, mixed_enabled):
    if not path.exists():
        return [],[arb_mat(NEW,NEW) for _ in range(2)],[arb_mat(OLD,NEW) for _ in range(2)] if mixed_enabled else None
    digest,body = gzip.decompress(path.read_bytes()).split(b'\n',1)
    check(digest==sha256(body).hexdigest().encode(), 'checkpoint payload SHA')
    data = parse(body)
    done = data['panels']
    check(data['schema']=='NUMERIA.P93V185B.WORKER_ACCUMULATOR.1' and data['context']==context
          and done==plan[:len(done)] and isinstance(data['B'],list)==mixed_enabled
          and all(type(i) is int for i in done) and len(data['D'])==2, 'checkpoint context/coverage')
    mixed = data['B']
    check(mixed is None or len(mixed)==2, 'both mixed parities')
    return done,[get_matrix(x,NEW,NEW) for x in data['D']],([get_matrix(x,OLD,NEW) for x in mixed]
                                                          if mixed_enabled else None)


def _worker(task):
    path, context, plan, with_mixed, checkpoints_only = task
    grid,a,pi,groups,err,inv,norm,onorm,js,betas,nodes,symbols = _GLOBAL
    with ctx.workprec(BITS):
        done,diagonal,mixed = read_state(path,context,plan,with_mixed)
        if checkpoints_only:
            check(done==plan,'checkpoint is not complete')
            return str(path)
        for index in plan[len(done):]:
            lo,hi,band = grid[index]
            mid,half = ball(F(lo+hi,2)),ball(F(hi-lo,2))
            raw,weighted,previous = ([],[]),([],[]),([],[])
            for x,g in nodes:
                t = mid+half*x
                s = acb(arb(1)/4,t/2).digamma().real-pi.log()-2-betas[band]
                s -= sum((c*(f*t).cos() for f,c in symbols),arb(0))
                factor = half*g*s
                values,history = fast_response(a,t,groups,err,inv,norm,onorm,js,pi)
                for p,v in enumerate(values):
                    raw[p].extend(v)
                    weighted[p].extend(factor*z for z in v)
                    if with_mixed:
                        previous[p].extend(history[p])
            for p in (0,1):
                scaled = arb_mat(ORDER,NEW,weighted[p])
                diagonal[p] += arb_mat(ORDER,NEW,raw[p]).transpose()*scaled
                if with_mixed:
                    mixed[p] += arb_mat(ORDER,OLD,previous[p]).transpose()*scaled
            done.append(index)
            if len(done)%CHECKPOINT_EVERY==0 or len(done)==len(plan):
                write_state(path,context,done,diagonal,mixed)
                print(f'{path.stem}: {len(done)}/{len(plan)} panels',flush=True)
    return str(path)


def run(args):
    global _GLOBAL
    panel_ids = reconstruct_partition()['assembled_reported']
    check(len(panel_ids)==248 and set(range(110,115))<=set(panel_ids), 'all 248 historically assembled panels')
    expected = archive_diagonals(args.archive,panel_ids)
    args.checkpoint_dir.mkdir(parents=True,exist_ok=True)
    mixed_enabled = args.raw_mixed_out is not None
    grid = panel_schedule()
    setup = {'source_script_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),
             'support_script_sha256':sha256(Path(__file__).with_name('recompute_increment.py').read_bytes()).hexdigest(),
             'archive_sha256':ARCHIVE_SHA,'gram_sha256':GRAM_SHA,'nodes_sha256':NODES_SHA,
             'geometry_sha256':GEO_SHA,'J_response_sha256':J_SHA,
             'precision':BITS,'GL_order':ORDER,'reciprocal_order':NRECIP,'mixed':mixed_enabled,'jobs':args.jobs}
    tasks = [(args.checkpoint_dir/f'worker-{i}.json.gz',{**setup,'worker':i},panel_ids[i::args.jobs],mixed_enabled,args.checkpoints_only)
             for i in range(args.jobs)]
    calibration = 0
    with ctx.workprec(BITS):
        if not args.checkpoints_only:
            width,points,w,errors,inverse,geometry = basis_records(args.prepared,args.responses)
            a,pi = ball(width),arb.pi()
            norm,atoms,j_out,_ = samples(a,points,w,errors,inverse,geometry)
            groups = spin_moments(points,atoms,w)
            error_vectors = [arb(0,(ball(e)*(2*a/pi).sqrt()).upper()) for e in errors]
            old_norm = [(-1)**(n//2)*(2*a*(2*n+1)/pi).sqrt() for n in range(2*LO)] if mixed_enabled else None
            calc = historical_beta(replay_source=True)
            beta = [ball(F(r['beta_exact'])) for r in calc['bands']]
            nodes = [arb.legendre_p_root(ORDER,i,weight=True) for i in range(ORDER)]
            check(all(g>0 for _,g in nodes) and sum((g for _,g in nodes),arb(0)).contains(2),'positive GL144')
            symbols = [(arb(q).log(),2*arb(p).log()/arb(q).sqrt()) for q,p in PRIMES]
            for pidx in (93,110,151,190,252,315,348):
                l,r,_ = grid[pidx]
                t = ball(F(l+r,2))
                direct,_ = envelope(a,w,errors,inverse,norm,atoms,j_out,t)
                fast,_ = fast_response(a,t,groups,error_vectors,inverse,norm,None,j_out,pi)
                check(all(x.overlaps(y) for p in (0,1) for x,y in zip(direct[p],fast[p],strict=True)),
                      'shared reciprocal moments disagree with independent direct summation')
                calibration += 1
            _GLOBAL = (grid,a,pi,groups,error_vectors,inverse,norm,old_norm,j_out,beta,nodes,symbols)
            print(f'Shared geometry prepared; {calibration} direct node spot checks overlap',flush=True)
            if args.jobs==1:
                _worker(tasks[0])
            else:
                with multiprocessing.get_context('fork').Pool(args.jobs) as pool:
                    pool.map(_worker,tasks)
        diagonal = [arb_mat(NEW,NEW) for _ in range(2)]
        mixed = [arb_mat(OLD,NEW) for _ in range(2)] if mixed_enabled else None
        all_ids,receipt = [],[]
        for path,context,plan,mode,_ in tasks:
            done,b,c = read_state(path,context,plan,mode)
            check(done==plan,'complete worker checkpoint')
            all_ids.extend(done)
            for p in (0,1):
                diagonal[p] += b[p]
                if mixed is not None:
                    mixed[p] += c[p]
            receipt.append({'worker':context['worker'],'sha256':sha256(path.read_bytes()).hexdigest(),'panels':len(done)})
        check(sorted(all_ids)==panel_ids,'each V182 panel used exactly once')
        matrices = [compare(x,y) for x,y in zip(diagonal,expected,strict=True)]
        if mixed is not None and not args.checkpoints_only:
            raw = {'schema':'NUMERIA.P93V185B.INDEPENDENT_SWEEP_RAW_B.1',
                   'v182_cumulative_sha256':FINAL_SUM_SHA,'panel_indices':panel_ids,
                   'parities':[matrix_bounds(m) for m in mixed],
                   'scope':'raw mixed block before R^T on the old side'}
            args.raw_mixed_out.write_bytes(gzip.compress(json.dumps(raw,separators=(',',':')).encode(),compresslevel=3,mtime=0))
    matched = all(r['overlap_entries']==NEW**2 and not r['disjoint_indices'] for r in matrices)
    return {'schema':'NUMERIA.P93V185B.ALL_ASSEMBLED_SWEEP.1','context':setup,'panels':panel_ids,
            'GL_nodes':ORDER*len(panel_ids),'checkpoints_only':args.checkpoints_only,'worker_receipts':receipt,
            'direct_response_spot_checks':calibration,'parities':matrices,'D_entire_cumulative_compatible':matched,
            'raw_B_replayed':mixed_enabled,'C_transformed_replayed':False,
            'omitted_panels_replayed':False,'head650_release':False,'crossing_certified':False,'RH_certified':False}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive',type=Path,required=True)
    p.add_argument('--prepared',type=Path,required=True)
    p.add_argument('--responses',type=Path,default=RESPONSES)
    p.add_argument('--checkpoint-dir',type=Path,required=True)
    p.add_argument('--jobs',type=int,choices=(1,2,3,4),default=2)
    p.add_argument('--raw-mixed-out',type=Path)
    p.add_argument('--checkpoints-only',action='store_true')
    p.add_argument('--out',type=Path,required=True)
    args = p.parse_args()
    result = run(args)
    args.out.write_text(json.dumps(result,indent=2)+'\n')
    check(result['D_entire_cumulative_compatible'],'a cumulative D entry is disjoint')


if __name__=='__main__':
    main()
