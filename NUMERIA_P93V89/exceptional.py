"""Directed exceptional debit and completion on the V88 Q600 moment space."""

import argparse
import csv
import hashlib
import io
import json
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from flint import arb, arb_mat, ctx

from NUMERIA_P93V40.bessel_energy import bessels_at_point
from NUMERIA_P93V85.prime23 import ball, endpoint
from NUMERIA_P93V87.enriched import _cholesky
from NUMERIA_P93V87.moment_budget import ETA, outer_budget
from NUMERIA_P93V87.phase import PI_LO, WIDTH_HIGH, require
from NUMERIA_P93V87.provenance import read_table
from NUMERIA_P93V87.refine import DENSITY_SCALE, SUBDIVISIONS, _subcells
from NUMERIA_P93V88.gram import BITS, NODES, identity, interpolation_weights, sample_kernel, source


ROOT = Path(__file__).resolve().parents[1]
V88_SHA = '27c4071215ac4f4ba4a3b9883ecf0506e1da55f4031af7071aad6667a8657747'
PROJECTED_MODES = 600
SIZE = 12
MIXED_COLUMNS = 4
EXPORT_EXPONENT = -100
REFINEMENT = 4


def _ceil(x):
    return -(-x.numerator//x.denominator)


def _decode(pair):
    return int(pair[0])*F(2)**pair[1]


def _symmetric(radius):
    return arb(0, radius.upper())


def unpack_matrix(data):
    """Read outward dyadic endpoint matrices without binary64 conversion."""
    entries = []
    for row in data:
        for lower, upper in row:
            lo, hi = _decode(lower), _decode(upper)
            require(lo <= hi, 'ordered dyadic endpoints')
            entries.append(arb(ball((lo+hi)/2), ball((hi-lo)/2).upper()))
    return arb_mat(len(data), len(data[0]), entries)


def pack_matrix(matrix):
    scale = F(2)**(-EXPORT_EXPONENT)
    def interval(value):
        low, high = endpoint(value.lower())*scale, endpoint(value.upper())*scale
        return [[str(low.numerator//low.denominator), EXPORT_EXPONENT], [str(_ceil(high)), EXPORT_EXPONENT]]
    return [[interval(matrix[i, j]) for j in range(matrix.ncols())] for i in range(matrix.nrows())]


def _gram_record(path):
    raw = Path(path).read_bytes()
    require(hashlib.sha256(raw).hexdigest() == V88_SHA, 'authenticated V88 archive SHA-256')
    with ZipFile(io.BytesIO(raw)) as archive:
        require(sorted(archive.namelist()) == ['SHA256SUMS', 'gram.json', 'replay.log'], 'V88 archive members')
        manifest = {name.removeprefix('./'): digest for digest, name in
                    (line.split() for line in archive.read('SHA256SUMS').decode('ascii').splitlines())}
        values = {name: archive.read(name) for name in ('gram.json', 'replay.log')}
    require(set(manifest) == set(values) and all(hashlib.sha256(raw).hexdigest() == manifest[name]
                for name, raw in values.items()), 'V88 archive internal SHA-256')
    gram = json.loads(values['gram.json'])
    require(gram['schema'] == 'NUMERIA.P93V88.REFINED_MOMENT_GRAM.1' and gram['both_gram_spaces_certified'] is True
            and gram['bits'] == BITS, 'V88 moment Gram premise')
    return gram


def _archive_cholesky(record, parity):
    sector = next(s for s in record['parities'] if s['parity'] == parity)
    result = next(s for s in sector['projected'] if s['removed_legendre_modes'] == PROJECTED_MODES)
    gram = unpack_matrix(result['gram_intervals'])
    require((gram.nrows(), gram.ncols()) == (SIZE, SIZE), 'Q600 Gram dimensions')
    lower, _ = _cholesky(gram)
    return gram, lower.solve(identity(SIZE))


def _kernel_geometry(width, src):
    a = ball(width)
    nodes = [t for block in src for t in block['nodes']]
    errors = [ball(x) for block in src for x in block['errors']]
    require(len(nodes) == NODES*3 and len(errors) == SIZE, 'V88 source geometry')
    weights = arb_mat(SIZE, len(nodes))
    for i, block in enumerate(src):
        for j, row in enumerate(block['weights']):
            for k, value in enumerate(row):
                weights[4*i+j, NODES*i+k] = ball(value)
    sample = [arb_mat(len(nodes), PROJECTED_MODES) for _ in (0, 1)]
    norms = [(-1)**(n//2)*(2*a*(2*n+1)/arb.pi()).sqrt() for n in range(2*PROJECTED_MODES)]
    for i, node in enumerate(nodes):
        x = a*ball(node)
        values = bessels_at_point(x.mid(), 2*PROJECTED_MODES-1)
        error = _symmetric(x.rad()/2)
        for p in (0, 1):
            for j, n in enumerate(range(p, 2*PROJECTED_MODES, 2)):
                sample[p][i, j] = norms[n]*(values[n]+error)
    return a, nodes, errors, weights, sample


def interpolation_debit(width, length, mass):
    """Operator bound factor for the N-node product or vector interpolation."""
    return 2*width*mass/PI_LO*(2*width*length)**NODES/factorial(NODES)


def _moment_weights(rows, step_scale, block):
    center = block['mid']*step_scale
    require(center.denominator == 1, 'integral fine-grid center')
    center = int(center)
    moments = [F(sum(d*((i+1-center)**(n+1)-(i-center)**(n+1)) for i, d in rows),
                 DENSITY_SCALE*(n+1)*step_scale**(n+1)) for n in range(NODES)]
    weights = interpolation_weights([t-block['mid'] for t in block['nodes']], moments, 0)
    return moments[0], weights


def _densities(src):
    cells = {int(left): int(d) for left, _, d in list(csv.reader(io.StringIO(read_table().decode('ascii'))))[1:]}
    standard = [(block['mass'], block['weights'][0]) for block in src]
    head = src[0]
    require(head['block'] == 68, 'selected exceptional refinement')
    l, r = int(16*head['left']), int(16*head['right'])
    parents = [(j, cells[j]) for j in range(l,r)]
    with ctx.workprec(192):
        old = dict(_subcells(parents, SUBDIVISIONS))
        fine = [(i, min(d, old[i//REFINEMENT])) for i,d in _subcells(parents, REFINEMENT*SUBDIVISIONS)]
    mass, weights = _moment_weights(fine, 16*REFINEMENT*SUBDIVISIONS, head)
    require(mass < head['mass'], 'strict pointwise dominated refinement reduces block 68 mass')
    return standard, [(mass, weights), *standard[1:]]


def _error_matrix(matrix, left_norms, perturbations):
    n = matrix.nrows()
    result = arb_mat(n, n)
    for i in range(n):
        for j in range(i+1):
            error = (left_norms[i]*perturbations[j]+left_norms[j]*perturbations[i]
                     +perturbations[i]*perturbations[j])
            result[i,j] = result[j,i] = matrix[i,j]+_symmetric(error)
    return result


def _certified_cap(matrix):
    n = matrix.nrows()
    floats = np.array([[float(matrix[i,j].mid()) for j in range(n)] for i in range(n)])
    seed = F(int(np.ceil(np.linalg.eigvalsh((floats+floats.T)/2)[-1]*10**9))+1,10**9)
    for extra in map(F, ('0','1/100000000','1/1000000','1/10000')):
        cap = max(F(0),seed+extra)
        try:
            _cholesky(ball(cap)*identity(n)-matrix)
        except ArithmeticError:
            continue
        return cap
    raise ArithmeticError('exceptional spectral cap inconclusive')


def _sector(width, src, geometry, record, density, parity):
    a, nodes, errors, weights, sample = geometry
    count = len(nodes)
    kernel = arb_mat(count,count)
    for i,t in enumerate(nodes):
        for j,u in enumerate(nodes[:i+1]):
            kernel[i,j] = kernel[j,i] = sample_kernel(a,t,u,parity)
    projected = kernel-sample[parity]*sample[parity].transpose()
    approx = weights*projected
    norms = [(sum((approx[i,j]*weights[i,j] for j in range(count)),arb(0)).sqrt()+errors[i]).upper()
             for i in range(SIZE)]
    gram, inv = _archive_cholesky(record,parity)
    fresh_gram = approx*weights.transpose()
    fresh_norms = [fresh_gram[i,i].sqrt().upper() for i in range(SIZE)]
    enclosure = _error_matrix(fresh_gram,fresh_norms,errors)
    require(all(gram[i,j].overlaps(enclosure[i,j]) for i in range(SIZE) for j in range(SIZE)),
            'V88 Gram intersects direct Q600 replay')
    value_cap = (2*a/arb.pi()).sqrt()
    ev = arb_mat(SIZE,count,[approx[i,j]+_symmetric(value_cap*errors[i])
                            for i in range(SIZE) for j in range(count)])
    row_weights = [ball(w) for _, values in density for w in values]
    c = arb_mat(SIZE,count,[ev[i,j]*row_weights[j] for i in range(SIZE) for j in range(count)])
    remainder = ball(sum(interpolation_debit(width,s['right']-s['left'],mass)
                         for s,(mass,_) in zip(src,density,strict=True)))
    product = c*ev.transpose()
    for i in range(SIZE):
        for j in range(i+1):
            product[j,i] = product[i,j] = product[i,j]+_symmetric(remainder*norms[i]*norms[j])
    dx = inv*product*inv.transpose()
    # First remove P600, then remove the V88 orthonormalized extra span.
    acted = c*projected*c.transpose()
    acted_norms = [acted[i,i].sqrt().upper() for i in range(SIZE)]
    action_errors = [remainder*n for n in norms]
    acted_true = _error_matrix(acted,acted_norms,action_errors)
    cross = inv*acted_true*inv.transpose()-dx*dx
    total = dx+ball(1/ETA)*cross
    # Raw mixed block P600 D_X U600. Its Gram tests all 600 rows, and the
    # first signed columns retain the concrete direction-to-mode action.
    legendre = c*sample[parity]
    legendre_gram = legendre*legendre.transpose()
    legendre_norms = [legendre_gram[i,i].sqrt().upper() for i in range(SIZE)]
    mixed_gram = inv*_error_matrix(legendre_gram,legendre_norms,action_errors)*inv.transpose()
    raw_columns = arb_mat(SIZE,MIXED_COLUMNS,[legendre[i,j]+_symmetric(action_errors[i])
                                             for i in range(SIZE) for j in range(MIXED_COLUMNS)])
    signed = inv*raw_columns
    return {'parity': parity, 'debit_dyadic_intervals': pack_matrix(total),
            'direct_dyadic_intervals': pack_matrix(dx), 'cross_gram_dyadic_intervals': pack_matrix(cross),
            'legendre_600_mixed_gram_dyadic_intervals': pack_matrix(mixed_gram),
            'legendre_600_mixed_gram_norm_upper_exact': str(_certified_cap(mixed_gram)),
            'exceptional_to_first_legendre_modes_dyadic_intervals': pack_matrix(signed),
            'first_legendre_degrees': [2*j+parity for j in range(MIXED_COLUMNS)],
            'direct_norm_upper_exact': str(_certified_cap(dx)),
            'cross_gram_norm_upper_exact': str(_certified_cap(cross)),
            'debit_norm_upper_exact': str(_certified_cap(total)),
            'vector_and_product_interpolation_remainder_factor_upper_exact': str(endpoint(remainder.upper()))}


def _eta_design():
    historic = json.loads((ROOT/'NUMERIA_P93V87'/'moment_budget.json').read_bytes())
    base = max(F(x) for x in historic['ordinary_caps_exact'].values())+F(historic['trials'][-1]['exceptional_exterior_norm_upper_exact'])
    target = F(49,25)
    step = 2**20
    eta_numerator = (target-base)*step
    alternate = F(eta_numerator.numerator//eta_numerator.denominator,step)
    require(ETA < alternate and base+alternate < target,'balanced exterior reserve')
    return {'baseline_eta_exact': str(ETA), 'alternate_eta_exact': str(alternate),
            'base_exterior_cap_exact': str(base), 'baseline_exterior_cap_exact': str(base+ETA),
            'alternate_exterior_cap_exact': str(base+alternate),
            'alternate_outer_budget': outer_budget(F(historic['width_exact']),base+alternate,SIZE),
            'completion_psd_debit_decreases': True, 'dominance_scope': 'exceptional head debit; outer Schur must be recharged'}


def run(archive):
    record = _gram_record(archive)
    width, src = source()
    require(F(record['width_exact']) == width and record['blocks'] == [s['block'] for s in src]
            and record['source_interpolation_errors_exact'] == [str(e) for s in src for e in s['errors']],
            'same V88 moment definitions and error budget')
    standard, refined = _densities(src)
    with ctx.workprec(BITS):
        geom = _kernel_geometry(width, src)
        parities = [_sector(width, src, geom, record, standard, p) for p in (0,1)]
        alternate = [_sector(width, src, geom, record, refined, p) for p in (0,1)]
    return {'schema': 'NUMERIA.P93V89.EXCEPTIONAL_MATRIX.1', 'v88_sha256': V88_SHA, 'width_exact': str(width),
            'bits': BITS, 'removed_legendre_modes': PROJECTED_MODES, 'eta_exact': str(ETA), 'parities': parities,
            'block_68_refinement': {'grid_denominator': 16*SUBDIVISIONS*REFINEMENT,
                                    'old_mass_exact': str(standard[0][0]), 'new_mass_exact': str(refined[0][0]),
                                    'pointwise_dominated_by_v88': True, 'parities': alternate},
            'eta_comparison': _eta_design(), 'head_certified': False, 'crossing_certified': False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument('--out',type=Path)
    output.add_argument('--verify',type=Path)
    args = parser.parse_args()
    data = run(args.archive)
    if args.verify:
        require(data == json.loads(args.verify.read_bytes()),'V89 exceptional matrix replay differs')
        print(f'Verified {args.verify}')
    else:
        args.out.write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='ascii')


if __name__ == '__main__':
    main()
