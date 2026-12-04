"""V85 directed localization with cell covariance and controlled Young factors."""

import argparse
import gzip
import json
from fractions import Fraction
from math import factorial, lcm
from pathlib import Path

import numpy as np
from flint import arb, ctx

from NUMERIA_P93V40.assembly import _bessels
from NUMERIA_P93V81.audit import SIGNED_PROOF, SIGNED_SHA256
from NUMERIA_P93V81.coupling import coupling
from NUMERIA_P93V81.localization import (
    CROSS_SCALE, PI_LO, CellMeanKernel, _arb, _endpoint, _local_pivot, _variance,
    cross_bounds, exact_schur,
)
from NUMERIA_P93V81.source import digest, groups, read_source, require


PARITIES = {'even': 1, 'odd': -1}
V81_CAP = Fraction(71, 40)
JOINT_CAP = Fraction(1773, 1000)
BITS = 192
COMPRESSED_MODES = 600
WITNESS_BLOCK = 60
SCHUR_WEIGHT_SCALE = Fraction(49, 50)


def _floor(value):
    return value.numerator // value.denominator


def _ceil(value):
    return -_floor(-value)


def _input():
    files, spectral, _, width = read_source()
    signed_bytes = SIGNED_PROOF.read_bytes()
    require(digest(signed_bytes) == SIGNED_SHA256, 'V81 signed localization archive')
    signed = json.loads(gzip.decompress(signed_bytes))
    require(signed['width_exact'] == str(width)
            and signed['table_sha256'] == spectral['table_sha256']
            and signed['spectral_certificate_sha256'] == digest(files['spectral.json']),
            'signed localization inputs')
    cells = [row for part in groups(files['deficit11.csv']) for row in part]
    left, right, deficits = np.array(cells, dtype=np.int64).T
    offsets = np.r_[0, np.flatnonzero(left[1:]-right[:-1] > 32)+1, len(cells)]
    require(offsets.tolist() == signed['block_cell_offsets'], 'signed localization block geometry')
    return width, left, offsets, [Fraction(int(d), 16_000_000) for d in deficits], signed


def trace_covariance(cells, masses, kernel):
    """Bound the residual from replacing evaluations by cell averages."""
    require(len(cells) == len(masses) and cells and min(masses) > 0, 'covariance geometry')
    even_part, reflected_part = arb(0), arb(0)
    direct = kernel.a/kernel.pi - kernel.mean(0)
    for cell, mass in zip(cells, masses, strict=True):
        endpoint0 = kernel.a*cell/8
        endpoint1 = kernel.a*(cell+1)/8
        reflected = 8*(endpoint1.si()-endpoint0.si())/kernel.pi - kernel.mean(2*cell+1)
        even_part += _arb(mass)*direct
        reflected_part += _arb(mass)*reflected
    caps = {p: _endpoint((even_part+sign*reflected_part).upper()) for p, sign in PARITIES.items()}
    require(min(caps.values()) > 0, 'positive covariance trace enclosure')
    return caps


def _diagonals(left, offsets, masses, signed, width):
    pivots = {p: [] for p in PARITIES}
    old = {p: list(map(Fraction, signed['local_caps_by_parity'][p])) for p in PARITIES}
    new = {p: [] for p in PARITIES}
    kernel = CellMeanKernel(width)
    for i, (start, stop) in enumerate(zip(offsets[:-1], offsets[1:], strict=True)):
        cells, mass = left[start:stop].tolist(), masses[start:stop]
        old_variance = _variance(mass, kernel)
        covariance = trace_covariance(cells, mass, kernel)
        for parity, sign in PARITIES.items():
            entries = [[kernel.signed(t, u, sign) for u in cells] for t in cells]
            mean_cap = old[parity][i]-old_variance
            pivots[parity].append(_local_pivot(entries, mass, mean_cap))
            new[parity].append(mean_cap + min(old_variance, covariance[parity]))
    require({p: str(min(v)) for p, v in pivots.items()} == signed['minimum_interval_pivot_by_parity'],
            'V81 directed LDL pivots')
    return old, new


def _budget(matrix, diagonal, initial, weights, target, denominator):
    """Exact row slack in common denominator units for one parity."""
    scaled = np.array([w*k*(denominator//(k-1)) for k, w in zip(initial, weights, strict=True)], dtype=object)
    sums = np.concatenate([matrix[i:i+64].astype(object)@scaled for i in range(0, len(initial), 64)])
    row_scale = [CROSS_SCALE*PI_LO*w*denominator for w in weights]
    slack = np.array([_floor((target-d*Fraction(k, k-1))*s)-value
                      for d, k, s, value in zip(diagonal, initial, row_scale, sums, strict=True)], dtype=object)
    require(min(slack) >= 0, 'initial Young factors exceed the joint target')
    return slack, row_scale


def reduce_young(matrix, diagonals, initial, weights, masses, target):
    """Decrease Young factors with exact simultaneous parity row tests."""
    factors = list(initial)
    require(len(factors) == len(masses) and all(type(k) is int and k >= 2 for k in factors)
            and np.all(matrix.diagonal() == 0), 'Young reduction inputs')
    denominator = lcm(*range(1, max(factors)))
    budgets = {p: _budget(matrix, d, factors, weights[p], target, denominator) for p, d in diagonals.items()}
    order = sorted((i for i, k in enumerate(factors) if k > 2), key=lambda i: (-masses[i], i))
    for i in order:
        old = factors[i]
        column = matrix[:, i].astype(object)
        for candidate in range(2, old):
            delta = candidate*(denominator//(candidate-1))-old*(denominator//(old-1))
            proposals = {}
            for parity, (slack, scale) in budgets.items():
                new_slack = slack - column*(delta*weights[parity][i])
                d, s = diagonals[parity][i], scale[i]
                before = _floor((target-d*Fraction(old, old-1))*s)
                after = _floor((target-d*Fraction(candidate, candidate-1))*s)
                new_slack[i] += after-before
                if min(new_slack) < 0:
                    break
                proposals[parity] = (new_slack, scale)
            if proposals.keys() == budgets.keys():
                factors[i] = candidate
                budgets = proposals
                break
    return factors


def _rows(matrix, diagonals, factors, weights):
    return {p: exact_schur(matrix, diagonals[p], factors, weights[p]) for p in PARITIES}


def _result(matrix, diagonals, factors, weights):
    bounds = _rows(matrix, diagonals, factors, weights)
    cap = max(c for c, _ in bounds.values())
    return {'c_exact': str(cap), 'millionth_upper': str(Fraction(_ceil(cap*10**6), 10**6)),
            'parities': {p: {'c_exact': str(c), 'worst_block': i} for p, (c, i) in bounds.items()}}


def _mean_fourier_legendre(cells, width, modes):
    """Cell-average Fourier–Legendre values, after removing i**degree."""
    a, pi = _arb(width), arb.pi()
    radius = arb(1)/32
    node = (arb(3)/5).sqrt()
    nodes = (-node, arb(0), node)
    weights = (arb(5)/18, arb(4)/9, arb(5)/18)
    # The normalized Fourier transform has 6th derivative <= sqrt(2a/pi)*a**6.
    # GL3 integrates the Taylor polynomial and both averaging masses are one.
    error = (2*(2*a/pi).sqrt()*(a*radius)**6/factorial(6)).upper()
    symmetric = arb(0, error)
    norms = [(2*a*(2*n+1)/pi).sqrt() for n in range(2*modes)]
    for cell in cells:
        middle = (arb(cell)+arb(1)/2)/16
        values = [arb(0)]*(2*modes)
        for x, w in zip(nodes, weights, strict=True):
            samples = _bessels(a*(middle+radius*x), 2*modes-1)
            values = [v+w*j for v, j in zip(values, samples, strict=True)]
        yield [norm*j+symmetric for norm, j in zip(norms, values, strict=True)]


def compressed_witness(cells, masses, width, factors):
    """Lower-bound the localized multiplier norm after exactly removing P600."""
    require(len(cells) == len(masses) and cells and min(masses) > 0
            and type(factors) is int and factors > 1, 'compressed witness geometry')
    kernel = CellMeanKernel(width)
    ball_masses = list(map(_arb, masses))
    total_mass = sum(ball_masses, arb(0))
    coefficients = [arb(0)]*(2*COMPRESSED_MODES)
    for values, mass in zip(_mean_fourier_legendre(cells, width, COMPRESSED_MODES), ball_masses, strict=True):
        coefficients = [a+v*mass for a, v in zip(coefficients, values, strict=True)]
    alpha = _arb(Fraction(factors, factors-1))
    result = {}
    for parity, sign in PARITIES.items():
        raw = sum((m*n*kernel.signed(t, u, sign)
                   for t, m in zip(cells, ball_masses, strict=True)
                   for u, n in zip(cells, ball_masses, strict=True)), arb(0))
        projection = sum((c*c for c in coefficients[int(sign < 0)::2]), arb(0))
        rayleigh = alpha*(raw-projection)/total_mass
        floor = Fraction(87, 50)
        require(rayleigh > _arb(floor), 'compressed witness lower cap')
        result[parity] = {'rayleigh_lower_exact': str(_endpoint(rayleigh.lower())),
                          'projection_upper_exact': str(_endpoint((alpha*projection/total_mass).upper()))}
    return {'block_index': WITNESS_BLOCK, 'head_modes_removed_per_parity': COMPRESSED_MODES,
            'v81_young_factor': factors, 'lower_bound_exact': str(floor), 'parities': result}


def _coupling_dominance(cap):
    old = coupling(V81_CAP)
    new = coupling(cap)
    scalar = ['edge_epsilon_upper_exact', 'edge_gamma_upper_exact']
    gram = ['edge_total_coefficient_upper_exact', 'cross_norm_squared_over_mu_upper_exact']
    require(all(old[key] == new[key] for key in scalar), 'edge constants')
    require(all(Fraction(new[key]) <= Fraction(old[key]) for key in gram), 'new scalar and edge Schur debits')
    require(all((a['left'], a['right']) == (b['left'], b['right'])
                and Fraction(a['schur_gram_coefficient_upper_exact']) >= Fraction(b['schur_gram_coefficient_upper_exact'])
                for a, b in zip(old['bands'], new['bands'], strict=True)), 'new spectral Schur Gram coefficients')
    require(new['pole_schur_debit']['numerator'] == old['pole_schur_debit']['numerator']
            and (new['pole_schur_debit']['factorial_argument'], new['pole_schur_debit']['factorial_power'])
            == (old['pole_schur_debit']['factorial_argument'], old['pole_schur_debit']['factorial_power'])
            and Fraction(new['pole_schur_debit']['denominator_scale_exact'])
            >= Fraction(old['pole_schur_debit']['denominator_scale_exact']), 'new pole Schur debit')
    floor = Fraction(new['tail_floor_lower_exact'])
    previous = Fraction(old['tail_floor_lower_exact'])
    require(floor > previous > 0, 'strict tail floor improvement')
    return {'tail_floor_millionth_lower': str(Fraction(_floor(floor*10**6), 10**6)),
            'tail_floor_gain_exact': str(floor-previous), 'schur_debits_nonincreasing': True}


def run():
    width, left, offsets, masses, signed = _input()
    trial = signed['trials']['adaptive_175']
    factors = trial['young_factors_by_block']
    weights = {p: trial['parities'][p]['weights'] for p in PARITIES}
    with ctx.workprec(BITS):
        old, new = _diagonals(left, offsets, masses, signed, width)
        matrix = cross_bounds(left, offsets, masses, width)
    baseline = _result(matrix, old, factors, weights)
    require(baseline['c_exact'] == trial['c_exact'] and Fraction(baseline['c_exact']) < V81_CAP,
            'original exact V81 weighted Schur rows')
    trace_only = _result(matrix, new, factors, weights)
    for parity in PARITIES:
        weights[parity] = list(weights[parity])
        original = weights[parity][WITNESS_BLOCK]
        weights[parity][WITNESS_BLOCK] = max(1, _floor(original*SCHUR_WEIGHT_SCALE))
    fixed = _result(matrix, new, factors, weights)
    require(Fraction(fixed['c_exact']) < Fraction(trace_only['c_exact']) < Fraction(baseline['c_exact']),
            'strict fixed-charge improvements')
    block_mass = [sum(masses[i:j]) for i, j in zip(offsets[:-1], offsets[1:], strict=True)]
    reduced = reduce_young(matrix, new, factors, weights, block_mass, JOINT_CAP)
    joint = _result(matrix, new, reduced, weights)
    require(Fraction(joint['c_exact']) <= JOINT_CAP < V81_CAP and all(k <= l for k, l in zip(reduced, factors, strict=True)),
            'joint Young improvement in Loewner order')
    changes = [[i, old, new] for i, (old, new) in enumerate(zip(factors, reduced, strict=True)) if old > new]
    require(changes, 'strict reduction of at least one head coefficient')
    joint['deterministic_search_cap_exact'] = str(JOINT_CAP)
    fixed['coupling'] = _coupling_dominance(Fraction(fixed['millionth_upper']))
    joint['coupling'] = _coupling_dominance(Fraction(joint['millionth_upper']))
    joint['changed_block_factors'] = changes
    joint['weighted_debit_mass_v81_exact'] = str(sum(k*m for k, m in zip(factors, block_mass, strict=True)))
    joint['weighted_debit_mass_v85_exact'] = str(sum(k*m for k, m in zip(reduced, block_mass, strict=True)))
    i, j = offsets[WITNESS_BLOCK:WITNESS_BLOCK+2]
    require((i, j) == (605, 623) and factors[WITNESS_BLOCK] == 32, 'V81 compression witness binding')
    with ctx.workprec(BITS):
        witness = compressed_witness(left[i:j].tolist(), masses[i:j], width, factors[WITNESS_BLOCK])
    return {'schema': 'NUMERIA.P93V85.LOCALIZATION.1', 'table_sha256': signed['table_sha256'],
            'signed_source_sha256': SIGNED_SHA256, 'width_exact': str(width), 'blocks': len(factors),
            'parity_head_modes': 600, 'v81_assembly_cap_exact': str(V81_CAP), 'v81_replayed': baseline,
            'covariance_trace_archive_weights': trace_only,
            'schur_weight_change': {'block_index': WITNESS_BLOCK, 'scale_exact': str(SCHUR_WEIGHT_SCALE),
                                    'rounding': 'floor with minimum weight 1'},
            'fixed_v81_young': fixed, 'joint': joint, 'joint_assembly_cap_exact': joint['millionth_upper'],
            'compressed_v81_lower_witness': witness,
            'scope': 'Localized positive deficit operator and resulting Loewner improvements at the fixed V81 width.',
            'full_head_reassembled': False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument('--out', type=Path)
    output.add_argument('--verify', type=Path)
    args = parser.parse_args()
    record = run()
    if args.verify:
        require(record == json.loads(args.verify.read_text(encoding='ascii')), 'V85 localization evidence differs')
        print(f'Verified {args.verify}')
    else:
        args.out.write_text(json.dumps(record, indent=2)+'\n', encoding='ascii')


if __name__ == '__main__':
    main()
