"""Independent Arb replay of both enriched D matrices for V182 panels 110–114."""

import argparse
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from flint import acb, arb, arb_mat, ctx, fmpq

from NUMERIA_P93V40.bessel_energy import bessels_at_point
from NUMERIA_P93V88.gram import gram_floor, identity, matrix_bounds
from NUMERIA_P93V89.provenance import enclosure
from NUMERIA_P93V92.exact_decimal import fraction_from_text
from NUMERIA_P93V95A.nodes import source
from NUMERIA_P93V183.assembly import metric
from NUMERIA_P93V183.beta import historical_beta

ROOT = Path(__file__).resolve().parents[1]
RESPONSES = ROOT/'NUMERIA_P93V127/evidence/responses.json'
ARCHIVE_SHA = 'a1014e7a55be84050e3ebe2519d4bc2a64d13beb729f04ad078f65624553a1c3'
INCREMENT_SHA = 'e3a3eabe3087973894a4f6cf58feb92ab50154436e210d84af505c25e772095e'
GRAM_SHA = '04ed6e3d3e7c5cc0d7b149da798657372130f13bf0ae9b2770ad03152e22e68a'
NODES_SHA = '1733f156e8f2c684d1304e81fc59d3e852f02ccb6236603ae5059121504cdc9a'
J_SHA = 'ec6f16a2fe776173daa93d74bf4a0b6847877cbb9a758a66c719f7537a90bda3'
GEO_SHA = 'd06551f9852ace7d664244549e08bab5af972821559c7993282f4a7685234c03'
BITS = 768
SCALE = 2**BITS
ORDER = 144
LO, HI, RANK = 600, 650, 12
PANELS = tuple(range(110, 115))
PRIMES = ((2, 2), (3, 3), (4, 2), (5, 5), (7, 7), (8, 2), (9, 3), (11, 11),
          (13, 13), (16, 2), (17, 17), (19, 19))


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def parse(raw):
    def unique(items):
        result = dict(items)
        check(len(items) == len(result), 'duplicate JSON key')
        return result
    return json.loads(raw, object_pairs_hook=unique)


def authentic(path, pin):
    raw = Path(path).read_bytes()
    check(sha256(raw).hexdigest() == pin, f'SHA-256 mismatch: {path}')
    return raw


def ball(q):
    q = F(q)
    return arb(fmpq(q.numerator, q.denominator))


def _ff(value):
    m, e = value.man_exp()
    return int(m)*F(2)**int(e)


def dyadic(value):
    m, e = value.man_exp()
    return [str(m), int(e)]


def lattice(endpoints):
    l, h = map(int, endpoints)
    check(l <= h, 'malformed endpoints')
    return arb((l, -BITS)).union(arb((h, -BITS)))


def pair_bounds(row):
    low, high = map(int, row)
    check(low <= high, 'malformed archived D enclosure')
    return F(low, SCALE), F(high, SCALE)


def input_record(path):
    authentic(path, ARCHIVE_SHA)
    with ZipFile(path) as z:
        check(len(z.namelist()) == len(set(z.namelist())) == 31, 'archive membership')
        member = z.read('final/band1_partial-CD.json.gz')
        check(sha256(member).hexdigest() == INCREMENT_SHA, 'increment member SHA')
    record = parse(gzip.decompress(member))
    check(record['schema'] == 'NUMERIA.P93V182.CD_BAND1_PARTIAL.1'
          and record['panels'] == list(PANELS) and len(record['groups']) == 15, 'increment identity')
    return [record['blocks'][f'{p}_D'] for p in (0, 1)]


def basis_records(prepared, response_path=RESPONSES):
    gram = parse(authentic(prepared/'refined-gram.json', GRAM_SHA))
    node = parse(authentic(prepared/'nodes.json', NODES_SHA))
    response = parse(authentic(response_path, J_SHA))
    check(response['gram_sha256'] == GRAM_SHA and response['source_hashes']['geometry'] == GEO_SHA
          and response['bits_fractional'] == BITS, 'public J source binding')
    width, blocks = source()
    check(F(node['width_exact']) == F(gram['width_exact']) == width and node['nodes'] == gram['nodes_per_block'] == 128
          and node['bits'] == gram['bits'] == BITS, 'archived V97 quadrature context')
    errors = [v for b in blocks for v in b['errors']]
    check(list(map(fraction_from_text, gram['source_interpolation_errors_exact'])) == errors, 'same twelve source errors')
    for b, n in zip(blocks, node['blocks'], strict=True):
        check(b['block'] == n['block']
              and b['nodes'] == list(map(fraction_from_text, n['nodes_exact']))
              and b['errors'] == list(map(fraction_from_text, n['source_errors_exact']))
              and [sum(map(abs, w)) for w in b['weights']] == list(map(fraction_from_text, n['weight_l1_exact'])),
              'same exact rational source interpolation')
    points = [x for b in blocks for x in b['nodes']]
    w = arb_mat(RANK, len(points))
    offset = 0
    for k, b in enumerate(blocks):
        for j, row in enumerate(b['weights']):
            for i, val in enumerate(row):
                w[4*k+j, offset+i] = ball(val)
        offset += len(b['nodes'])
    check(len(points) == 384 and len(errors) == RANK, 'expected source atom geometry')
    inverse = []
    for p, rec in enumerate(gram['parities']):
        prog = rec['projected'][0]
        check(rec['parity'] == p and prog['removed_legendre_modes'] == LO, 'same old projected Gram')
        g = arb_mat([[enclosure(x) for x in row] for row in prog['gram_intervals']])
        l, floor, _ = gram_floor(g)
        check(floor > 0, 'positive authenticated Gram')
        inverse.append(l.solve(identity(RANK)))
    return width, points, w, errors, inverse, response['geometry']


def evaluated_bessels(x):
    values = bessels_at_point(x.mid(), 2*HI-1)
    err = arb(0, (x.rad()/2).upper())
    return values, err


def samples(a, points, weights, errors, inverse, geometry):
    norm = [(-1)**(n//2)*(2*a*(2*n+1)/arb.pi()).sqrt()
            for n in range(2*LO, 2*HI)]
    leg = [arb_mat(len(points), HI-LO), arb_mat(len(points), HI-LO)]
    atoms = []
    for i, t in enumerate(points):
        ti = ball(t)
        b, e = evaluated_bessels(a*ti)
        atoms.append((ti, ti*(b[2*LO-1]+e), ti*(b[2*LO]+e)))
        for p in (0, 1):
            for j, n in enumerate(range(2*LO+p, 2*HI, 2)):
                leg[p][i,j] = norm[n-2*LO]*(b[n]+e)
    j_out, stats = [], []
    for p in (0, 1):
        raw = weights*leg[p]
        for i in range(RANK):
            for j in range(HI-LO):
                raw[i,j] += arb(0, ball(errors[i]).upper())
        actual = (inverse[p]*raw).transpose()
        ref = geometry[p]
        check(ref['parity'] == p and len(ref['J_intervals_lattice']) == HI-LO, 'J parity and dimension')
        old = arb_mat([[lattice(x) for x in row] for row in ref['J_intervals_lattice']])
        count = sum(x.overlaps(y) for x, y in zip(actual.entries(), old.entries(), strict=True))
        check(count == RANK*(HI-LO), f'source J disagrees in parity {p}')
        # Use only the newly calculated J in the D integrals.
        j_out.append(actual)
        _, metric_floor, _ = metric(actual)
        stats.append({'parity': p, 'J_entries_matched': count,
                      'independent_metric_floor_lower_dyadic': dyadic(metric_floor),
                      'J_independent_max_width_upper_dyadic': dyadic(2*max(x.rad().upper() for x in actual.entries()))})
    return norm, atoms, j_out, stats


def envelope(a, weights, errors, inverse, norm, atoms, j_out, t, old_norm=None):
    """Exact signed atom sum of the Q600 kernel and fresh Legendre responses."""
    b, e = evaluated_bessels(a*t)
    low = b[2*LO-1]+e
    high = b[2*LO]+e
    scale = a*a*t/arb.pi()
    k = ([], [])
    for s, p_low, p_high in atoms:
        positive = p_low*high
        negative = p_high*low
        left = (positive-negative)/(t-s)
        right = (positive+negative)/(t+s)
        k[0].append(scale*(left+right))
        k[1].append(scale*(left-right))
    values, prior = [], []
    error_scale = (2*a/arb.pi()).sqrt()
    for p in (0, 1):
        u = weights*arb_mat(len(atoms),1,k[p])
        for i, err in enumerate(errors):
            u[i,0] += arb(0, (ball(err)*error_scale).upper())
        u = inverse[p]*u
        v = j_out[p]*u
        values.append([norm[n-2*LO]*(b[n]+e)-v[i,0]
                       for i,n in enumerate(range(2*LO+p,2*HI,2))])
        if old_norm is not None:
            prior.append([old_norm[n]*(b[n]+e) for n in range(p,2*LO,2)]+list(u.entries()))
    return values, prior


def compare(matrix, archived):
    check(len(archived) == HI-LO and all(len(row)==HI-LO for row in archived), 'D shape')
    count, inside, other, bad = 0, 0, 0, []
    width, difference = F(0), F(0)
    for i,j in ((i,j) for i in range(HI-LO) for j in range(HI-LO)):
        a,b = pair_bounds(archived[i][j])
        x = matrix[i,j]
        lo, hi = _ff(x.lower()), _ff(x.upper())
        count += int(lo <= b and a <= hi)
        inside += int(a <= lo and hi <= b)
        other += int(lo <= a and b <= hi)
        width = max(width, hi-lo)
        difference = max(difference, abs(lo-b), abs(hi-a))
        if hi<a or b<lo:
            bad.append([i,j])
    return {'overlap_entries':count, 'independent_inside_archive':inside, 'archive_inside_independent':other,
            'disjoint_indices':bad, 'independent_width_exact':str(width),
            'independent_vs_archived_max_entry_difference_upper_exact':str(difference)}


def run(archive, prepared, mixed_out=None, response_path=RESPONSES):
    historical = input_record(archive)
    d = historical_beta(replay_source=True)
    beta = F(d['bands'][1]['beta_exact'])
    cut = sorted({*(F(i,4) for i in range(65)), *range(16,4500,16), 0,500,1000,2000,3000,4000,4250,4500})
    grid = list(zip(cut, cut[1:]))
    check(len(grid)==349 and grid[110][0]==736 and grid[114][1]==816, 'exact index and panel coverage')
    with ctx.workprec(BITS):
        width, points, w, errors, inverse, geometry = basis_records(prepared,response_path)
        a = ball(width)
        norm, atoms, j_out, stats = samples(a, points, w, errors, inverse, geometry)
        dmat = [arb_mat(HI-LO,HI-LO), arb_mat(HI-LO,HI-LO)]
        mixed = [arb_mat(LO+RANK,HI-LO) for _ in range(2)] if mixed_out else None
        old_norm = [(-1)**(n//2)*(2*a*(2*n+1)/arb.pi()).sqrt()
                    for n in range(2*LO)] if mixed_out else None
        nodes = [arb.legendre_p_root(ORDER,i,weight=True) for i in range(ORDER)]
        check(all(g>0 for _,g in nodes) and sum((g for _,g in nodes),arb(0)).contains(2), 'fresh positive GL144')
        frequencies = [(arb(q).log(),2*arb(p).log()/arb(q).sqrt()) for q,p in PRIMES]
        offset = arb.pi().log()+2+ball(beta)
        for index in PANELS:
            left, right = grid[index]
            center, half = ball(F(left+right,2)), ball(F(right-left,2))
            rows, weighted, old_rows = [[],[]], [[],[]], [[],[]]
            for x, g in nodes:
                t = center+half*x
                symbol = acb(arb(1)/4,t/2).digamma().real-offset
                symbol -= sum((c*(f*t).cos() for f,c in frequencies), arb(0))
                factor = g*half*symbol
                values, prior = envelope(a,w,errors,inverse,norm,atoms,j_out,t,old_norm)
                for p,v in enumerate(values):
                    rows[p].extend(v)
                    weighted[p].extend(factor*z for z in v)
                    if mixed_out:
                        old_rows[p].extend(prior[p])
            for p in (0,1):
                scaled = arb_mat(ORDER,HI-LO,weighted[p])
                dmat[p] += arb_mat(ORDER,HI-LO,rows[p]).transpose()*scaled
                if mixed_out:
                    mixed[p] += arb_mat(ORDER,LO+RANK,old_rows[p]).transpose()*scaled
            print(f'Independent D panel {index} complete', flush=True)
        for p,row in enumerate(stats):
            row.update(compare(dmat[p],historical[p]))
        check(all(row['overlap_entries']==(HI-LO)**2 for row in stats), 'a D entry was disjoint')
        if mixed_out:
            record = {'schema':'NUMERIA.P93V185B.INDEPENDENT_RAW_B_INCREMENT.1',
                      'archived_increment_sha256': INCREMENT_SHA, 'parities': [matrix_bounds(x) for x in mixed],
                      'panel_indices': list(PANELS), 'source_gram_sha256': GRAM_SHA,
                      'scope': 'raw B before applying R* on the old side'}
            mixed_out.write_bytes(gzip.compress(json.dumps(record,separators=(',',':')).encode(),mtime=0))
    return {'schema':'NUMERIA.P93V185B.INDEPENDENT_D_INCREMENT.1','working_precision_bits':BITS,
            'archive_sha256':ARCHIVE_SHA,'increment_member_sha256':INCREMENT_SHA,
            'gram_sha256':GRAM_SHA,'rational_nodes_sha256':NODES_SHA,'compared_v126_J_sha256':J_SHA,
            'independent_J_used':True,'independent_signed_atomic_kernel_used':True,
            'attached_code_executed':False,'panel_indices':list(PANELS),'GL_nodes_each_panel':ORDER,
            'source_atoms':len(points),'GL_nodes_checked':ORDER*len(PANELS),'parities':stats,
            'scope':'discrete regular and directional D quadrature for this V182 increment only',
            'raw_B_computed':mixed_out is not None,'C_replayed':False,
            'cumulative_248_panels_replayed':False,'head650_release':False,
            'crossing_certified':False,'RH_certified':False}


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--archive',type=Path,required=True)
    cli.add_argument('--out',type=Path,required=True)
    cli.add_argument('--raw-mixed-out',type=Path)
    cli.add_argument('--prepared',type=Path,required=True,help='directory with pinned V97 refined-gram.json and nodes.json')
    cli.add_argument('--responses',type=Path,default=RESPONSES,help='published V126 responses.json')
    args=cli.parse_args()
    result=run(args.archive,args.prepared,args.raw_mixed_out,args.responses)
    args.out.write_text(json.dumps(result,indent=2)+'\n')
