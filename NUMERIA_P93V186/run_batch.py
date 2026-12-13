"""Shared-preparation, blocked Arb evaluator for selected V182 panels."""

import argparse
import gzip
import json
from pathlib import Path
from time import perf_counter

from flint import acb, arb, arb_mat, ctx

from NUMERIA_P93V88.gram import matrix_bounds
from NUMERIA_P93V183.audit import reconstruct_partition
from NUMERIA_P93V185B import recompute_increment as historical
from NUMERIA_P93V185E.arb_pilot import HISTORICAL_EVALUATOR, atomic, digest, nodes_and_rule, pack, selection
from NUMERIA_P93V185G.bound_rule import RULE_SHA, bound_nodes


BITS = historical.BITS
OLD = historical.LO+historical.RANK
NEW = historical.HI-historical.LO
RANK = historical.RANK
ORDER = historical.ORDER
NRECIP = 64
EVALUATOR = 'V186-shared-reciprocal-64-blocked-Arb-1'
EDGES = (0, 500, 1000, 2000, 3000, 4000, 4250, 4500)
CYLINDRICAL_DEGREES = (0, 1199, 1200, 1299)


def require(ok,message):
    if not ok:
        raise ArithmeticError(message)


def panel_schedule():
    cuts = sorted({*(historical.F(i,4) for i in range(65)), *range(16,4500,16), *EDGES})
    grid = []
    for left,right in zip(cuts,cuts[1:]):
        band = next(i for i,(lo,hi) in enumerate(zip(EDGES,EDGES[1:])) if lo<=left<right<=hi)
        grid.append((historical.F(left),historical.F(right),band))
    require(len(grid)==349, 'historical panel partition')
    return grid


def common_moments(points,atoms,weights):
    """Signed rational source weights and forward Bessel enclosures are shared."""
    result = []
    for column in range(0,len(points),128):
        t = points[column:column+128]
        center = (min(t)+max(t))/2
        radius = max(abs(x-center) for x in t)
        gap = center-EDGES[-1]
        require(len(t)==128 and 0<radius<gap, 'separated reciprocal expansion')
        q = radius/gap
        debit = historical.ball(q**NRECIP/(gap*(1-q)))
        powers = []
        for x in t:
            z = historical.ball(center-x)
            row = [arb(1)]
            for _ in range(NRECIP-1):
                row.append(row[-1]*z)
            powers.append(row)
        powers = arb_mat(powers)
        both = []
        for m in (1,2):
            vals = arb_mat(4,128,[weights[4*(column//128)+j,column+i]*atoms[column+i][m]
                                  for j in range(4) for i in range(128)])
            coeff = (vals*powers).tolist()
            radius_rows = [(debit*sum((abs(vals[j,i]) for i in range(128)),arb(0))).upper()
                           for j in range(4)]
            both.append([(v,arb(0,r)) for v,r in zip(coeff,radius_rows,strict=True)])
        result.append((historical.ball(center),both))
    return result


def _eval(inv, coeff, error):
    value = arb(0)
    for c in reversed(coeff):
        value = value*inv+c
    return value*inv+error


def moment_responses(a,t,basis,evaluator,*,details=False):
    pi,moments,errors,inverse,norm,new_norm,j = basis
    x = a*t
    b,e = evaluator(x)
    left,right = b[2*historical.LO-1]+e,b[2*historical.LO]+e
    scale = a*a*t/pi
    raw = [[],[]]
    for center,(fst,snd) in moments:
        minus,plus = 1/(center-t),1/(center+t)
        for (u,w),(v,z) in zip(fst,snd,strict=True):
            separated = -right*_eval(minus,u,w)+left*_eval(minus,v,z)
            reflected = right*_eval(plus,u,w)+left*_eval(plus,v,z)
            raw[0].append(scale*(separated+reflected))
            raw[1].append(scale*(separated-reflected))
    newer,older = [],[]
    for p in (0,1):
        moment = inverse[p]*arb_mat(RANK,1,[x+e for x,e in zip(raw[p],errors,strict=True)])
        projection = j[p]*moment
        newer.append([new_norm[n-2*historical.LO]*(b[n]+e)-projection[i,0]
                      for i,n in enumerate(range(2*historical.LO+p,2*historical.HI,2))])
        older.append([norm[n]*(b[n]+e) for n in range(p,2*historical.LO,2)]+list(moment.entries()))
    return newer,older,(x,b,e) if details else None


def cylindrical_spot(arguments):
    x,b,e = arguments
    used = {}
    for degree in CYLINDRICAL_DEGREES:
        for bits in (1536,3072,6144,8192):
            with ctx.workprec(bits):
                mid = x.mid()
                y = (arb.pi()/(2*mid)).sqrt()*mid.bessel_j(arb(degree)+arb(1)/2)
                valid = y.is_finite() and y.rad() < arb((1,-720)) and abs(y)<2
            if valid:
                break
        require(valid and (y+e).overlaps(b[degree]+e), 'separate cylindrical spot disagrees')
        used[str(bits)] = used.get(str(bits),0)+1
    return used


def cylindrical_vector(x, first, stats):
    """Independently evaluate every needed half-integer order at fixed tiers."""
    old,reference_error = HISTORICAL_EVALUATOR(x)
    mid = x.mid()
    error = arb(0,(x.rad()/2).upper())
    nmax = 2*historical.HI
    pending = list(range(first,nmax))
    result = [arb(0)]*nmax
    for bits in (1536,3072,6144,8192):
        with ctx.workprec(bits):
            scale = (arb.pi()/(2*mid)).sqrt()
            deferred = []
            for n in pending:
                y = scale*mid.bessel_j(arb(2*n+1)/2)
                if y.is_finite() and y.rad()<arb((1,-720)) and abs(y)<2:
                    result[n] = y
                else:
                    deferred.append(n)
        stats[str(bits)] = stats.get(str(bits),0)+len(pending)-len(deferred)
        pending = deferred
        if not pending:
            break
    require(not pending,'cylindrical precision tier exhausted')
    require(all((result[n]+error).overlaps(old[n]+reference_error) for n in range(first,nmax)),
            'cylindrical vector disagrees with historical directed recurrence')
    return result,error


def blocked_grams(rows,weighted,old_rows,block):
    diagonal,mixed = [],[]
    for p in (0,1):
        d,b = arb_mat(NEW,NEW),arb_mat(OLD,NEW)
        require(len(rows[p])==len(weighted[p])==ORDER*NEW and len(old_rows[p])==ORDER*OLD,
                'full panel design shapes')
        for start in range(0,ORDER,block):
            stop = min(start+block,ORDER)
            n = stop-start
            raw = arb_mat(n,NEW,rows[p][start*NEW:stop*NEW])
            prior = arb_mat(n,OLD,old_rows[p][start*OLD:stop*OLD])
            scaled = arb_mat(n,NEW,weighted[p][start*NEW:stop*NEW])
            d += raw.transpose()*scaled
            b += prior.transpose()*scaled
        for i in range(NEW):
            for j in range(i):
                x = d[i,j].intersection(d[j,i])
                require(x.is_finite(),'D symmetry')
                d[i,j]=d[j,i]=x
        require(all(x.is_finite() for x in d.entries()+b.entries()),'finite panel matrices')
        diagonal.append(d)
        mixed.append(b)
    return diagonal,mixed


def artifact_paths(out,index):
    return out/f'panel-{index:03d}.json.gz',out/f'panel-{index:03d}.sha256'


def import_checkpoint(path,pin,context):
    require(path.exists()==pin.exists(),'incomplete panel checkpoint')
    if not path.exists():
        return None
    raw = path.read_bytes()
    h = digest(raw)
    require(h==pin.read_text().strip(),'panel checkpoint SHA')
    record = historical.parse(gzip.decompress(raw))
    require(record['context']==context and record['full_panel'] is True
            and record['archive_containment_verified'] is False and record['C']==[],
            'checkpoint flags and mathematical context')
    for k,n in (('D',NEW),('B',OLD)):
        require(len(record[k])==2 and all(len(m)==n and all(len(r)==NEW for r in m) for m in record[k]),
                'checkpoint exact matrix shapes')
    return h


def precision_limit(path, pin):
    """Record the exact historical context before any cached panel can be used."""
    historical.authentic(path/'refined-gram.json',historical.GRAM_SHA)
    historical.authentic(path/'nodes.json',historical.NODES_SHA)
    if pin is not None:
        historical.authentic(pin,RULE_SHA)


def run(args):
    entered = perf_counter()
    allowed = set(reconstruct_partition()['assembled_reported'])
    indices = selection(args.panels,349)
    require(set(indices)<=allowed,'requested panel was not assembled in V182')
    args.out.mkdir(parents=True,exist_ok=True)
    precision_limit(args.prepared,args.gl144)
    grid = panel_schedule()
    beta_report = historical.historical_beta(replay_source=True)
    betas = [historical.F(b['beta_exact']) for b in beta_report['bands']]
    contexts, cached = {},{}
    for index in indices:
        l,r,band = grid[index]
        contexts[index]={'panel':index,'node_indices':list(range(ORDER)),'backend':args.backend,'bits':BITS,
                         'evaluator_revision':EVALUATOR,'kernel_method':args.kernel,'block_size':args.block,
                         'gram_sha256':historical.GRAM_SHA,'source_nodes_sha256':historical.NODES_SHA,
                         'response_sha256':historical.J_SHA,'rule_source_compatible':True,
                         'source_rule_sha256':RULE_SHA,
                         'factor_sha256':None,'interval':[str(l),str(r)],'beta_exact':str(betas[band])}
        cached[index] = import_checkpoint(*artifact_paths(args.out,index),contexts[index])
    prep_seconds = 0.0
    source_bessel = {}
    rule_report = None
    reports = []
    missing = [i for i in indices if cached[i] is None]
    with ctx.workprec(BITS):
        if missing:
            start = perf_counter()
            width,points,w,errors,inverse,geometry = historical.basis_records(args.prepared)
            a,pi = historical.ball(width),arb.pi()
            if args.backend=='cylindrical':
                previous = historical.evaluated_bessels
                try:
                    historical.evaluated_bessels = lambda x: cylindrical_vector(x,2*historical.LO-1,source_bessel)
                    new_norm,atoms,j,_ = historical.samples(a,points,w,errors,inverse,geometry)
                finally:
                    historical.evaluated_bessels = previous
            else:
                new_norm,atoms,j,_ = historical.samples(a,points,w,errors,inverse,geometry)
            old_norm = [(-1)**(n//2)*(2*a*(2*n+1)/pi).sqrt() for n in range(2*historical.LO)]
            source_errors = [arb(0,(historical.ball(e)*(2*a/pi).sqrt()).upper()) for e in errors]
            basis = (pi,common_moments(points,atoms,w),source_errors,inverse,old_norm,new_norm,j)
            if args.gl144 is None:
                nodes,rule_report = bound_nodes()
                require(rule_report['GL144_source_binding'] is True,'reconstructed GL144 source context')
            else:
                nodes,rule_bound = nodes_and_rule(args.gl144)
                require(rule_bound,'archived GL144 source context')
                rule_report = {'GL144_source_binding':True,'rule_document_sha256':RULE_SHA,'archive_bytes_checked':True}
            frequencies = [(arb(q).log(),2*arb(p).log()/arb(q).sqrt()) for q,p in historical.PRIMES]
            prep_seconds = perf_counter()-start
            print(f'Shared basis and moment preparation {prep_seconds:.3f}s, {len(points)} source atoms',flush=True)
        for index in indices:
            started = perf_counter()
            if cached[index] is not None:
                reports.append({'panel':index,'reused':True,'sha256':cached[index]})
                continue
            left,right,band = grid[index]
            center,half = historical.ball((left+right)/2),historical.ball((right-left)/2)
            shift = pi.log()+2+historical.ball(betas[band])
            rows,weighted,prior_rows = [[],[]],[[],[]],[[],[]]
            direct_seconds, moment_seconds, cyl_check, all_cylindrical = 0.0,0.0,{},{}
            evaluate = (lambda x: cylindrical_vector(x,0,all_cylindrical)) if args.backend=='cylindrical' else HISTORICAL_EVALUATOR
            matched = 0
            for k,(x,g) in enumerate(nodes):
                t = center+half*x
                spot = k in (0,47,95,143)
                if args.kernel=='moments' or spot:
                    t0 = perf_counter()
                    fast,fold,details = moment_responses(a,t,basis,evaluate,details=spot)
                    if spot:
                        moment_seconds += perf_counter()-t0
                if args.kernel=='direct' or spot:
                    t0 = perf_counter()
                    direct,dold = historical.envelope(a,w,errors,inverse,new_norm,atoms,j,t,old_norm)
                    if spot:
                        direct_seconds += perf_counter()-t0
                if spot:
                    for pair in ((fast,direct),(fold,dold)):
                        require(all(a0.overlaps(b0) for av,bv in zip(*pair,strict=True)
                                    for a0,b0 in zip(av,bv,strict=True)), 'reciprocal/direct responses')
                        matched += sum(len(r) for r in pair[0])
                    if args.backend=='historical':
                        for q,n in cylindrical_spot(details).items():
                            cyl_check[q] = cyl_check.get(q,0)+n
                values,old = (fast,fold) if args.kernel=='moments' else (direct,dold)
                s = acb(arb(1)/4,t/2).digamma().real-shift
                s -= sum((c*(f*t).cos() for f,c in frequencies),arb(0))
                for p,v in enumerate(values):
                    rows[p].extend(v)
                    weighted[p].extend(g*half*s*y for y in v)
                    prior_rows[p].extend(old[p])
                if (k+1)%24==0:
                    print(f'Panel {index}: {k+1}/{ORDER} nodes',flush=True)
            compute_seconds = perf_counter()-started
            s = perf_counter()
            d,b = blocked_grams(rows,weighted,prior_rows,args.block)
            blocked_seconds = perf_counter()-s
            s = perf_counter()
            whole_d,whole_b = blocked_grams(rows,weighted,prior_rows,ORDER)
            whole_seconds = perf_counter()-s
            require(all(x.overlaps(y) for m,n in zip(d+b,whole_d+whole_b,strict=True)
                        for x,y in zip(m.entries(),n.entries(),strict=True)),'blocked and unblocked Arb products')
            path,pin = artifact_paths(args.out,index)
            data = pack({'context':contexts[index],'full_panel':True,'archive_containment_verified':False,
                         'B':[matrix_bounds(m) for m in b],'D':[matrix_bounds(m) for m in d],'C':[]})
            h = digest(data)
            atomic(path,data)
            atomic(pin,(h+'\n').encode())
            report={'panel':index,'GL_nodes':ORDER,'reused':False,'sha256':h,'artifact_bytes':len(data),
                    'archived_C_or_D_compared':False,'checkpoint_has_unpinned_C':False,
                    'direct_node_spot_checks':4,'direct_response_intersections':matched,
                    'cylindrical_spot_values':sum(cyl_check.values()),'cylindrical_precision_counts':cyl_check,
                    'all_cylindrical_GL_values':sum(all_cylindrical.values()),
                    'cylindrical_GL_precision_counts':all_cylindrical,
                    'full_cylindrical_evaluation':args.backend=='cylindrical',
                    'historical_recurrence_used_for_every_GL_node':True,
                    'moments_spot_seconds':moment_seconds,'direct_spot_seconds':direct_seconds,
                    'nodal_computation_seconds':compute_seconds,'blocked_product_seconds':blocked_seconds,
                    'single_product_seconds':whole_seconds,'timings_include_artifact_seconds':perf_counter()-started}
            reports.append(report)
            print(f'Panel {index}: prepared and checkpointed, {report["timings_include_artifact_seconds"]:.3f}s',flush=True)
    outcome={'schema':'NUMERIA.P93V186.SHARED_BATCH.1','bits':BITS,'panel_indices':list(indices),
             'method':args.kernel,'backend':args.backend,'block_size':args.block,
             'GL_rule_archive_check':args.gl144 is not None,'GL_rule_replay':rule_report,
             'cylindrical_source_bessel_values':sum(source_bessel.values()),
             'cylindrical_source_precision_counts':source_bessel,
             'shared_preparation_runs':int(bool(missing)),'shared_preparation_seconds':prep_seconds,
             'new_panels':len(missing),'new_GL_nodes':ORDER*len(missing),'panels':reports,
             'total_seconds':perf_counter()-entered,
             'head650_release':False,'crossing_certified':False,'RH_certified':False}
    atomic(args.out/'measurements.json',(json.dumps(outcome,indent=2)+'\n').encode())
    return outcome


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--prepared',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--panels',required=True)
    p.add_argument('--gl144',type=Path)
    p.add_argument('--block',type=int,default=24,choices=(12,24,36,48,72,144))
    p.add_argument('--kernel',choices=('moments','direct'),default='moments')
    p.add_argument('--backend',choices=('cylindrical','historical'),default='cylindrical')
    args = p.parse_args()
    require(args.kernel=='moments' or args.backend=='historical',
            'full cylindrical backend requires the shared-moment kernel')
    run(args)


if __name__=='__main__':
    main()
