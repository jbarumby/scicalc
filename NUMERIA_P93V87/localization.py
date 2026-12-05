"""Directed rank-three localization for the authenticated V86 deficit."""

import argparse
import hashlib
import json
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

import numpy as np
from flint import arb, ctx

from NUMERIA_P93V81.localization import (
    CROSS_SCALE, PI_LO, CellMeanKernel, _adaptive_factors, _arb, _endpoint,
    _local_pivot, _propose_weights, _variance, certify_local_block, exact_schur,
)
from NUMERIA_P93V85.localization import trace_covariance
from NUMERIA_P93V85.prime23 import trial_width
from NUMERIA_P93V86.directional import block_geometry
from NUMERIA_P93V86.replay import P, START, STOP

from .phase import cross_bounds


TABLE_SHA = '01b61bdcbba51b281ba17b7bd69cc36f2b2ae4bf517ae55a5e6092b1c6847c1d'
SPECTRAL_SHA = '2722e64223e8538e0704190a8bd003608ed0565c682abef302b57280a920d717'
HEAVY = (68, 175, 424)
HEAVY_SUPPORTS = ((84258, 84276), (107610, 107628), (170839, 170856))
ORDINARY_TARGET = F(91, 50)
HEAVY_FACTORS = tuple(map(F, ('17/16', '13/12', '11/10', '10/9', '9/8', '7/6', '6/5', '5/4', '3/2', '2')))
CELL_MEAN_FACTORS = tuple(map(F, ('129/128', '65/64', '41/40', '33/32', '25/24', '17/16', '13/12', '11/10', '9/8', '2')))
TARGET = F(49, 25)
PARITIES = {'even': 1, 'odd': -1}
LATTICE = 2**50
PHASE_UNIT = F(1, CROSS_SCALE)/PI_LO


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def _ceil(value):
    return -(-value.numerator//value.denominator)


def _sqrt_upper(value):
    require(value >= 0, 'nonnegative squared norm bound')
    scaled = _ceil(value*LATTICE**2)
    return F(isqrt(scaled-1)+1, LATTICE) if scaled else F(0)


def _cap(r, ordinary, b_squared):
    discriminant = (r-ordinary)**2+4*b_squared
    return (r+ordinary+_sqrt_upper(discriminant))/2


def check_input(table, certificate):
    table, certificate = Path(table), Path(certificate)
    proof = certificate.read_bytes()
    require(hashlib.sha256(table.read_bytes()).hexdigest() == TABLE_SHA
            and hashlib.sha256(proof).hexdigest() == SPECTRAL_SHA, 'authenticated V86 payloads')
    spectral = json.loads(proof)
    require(spectral['schema'] == 'NUMERIA.P93V86.TWELVE_TERM_REPLAY.1'
            and spectral['status'] == 'certified' and spectral['table_sha256'] == TABLE_SHA
            and (spectral['start'], spectral['stop']) == (START, STOP)
            and spectral['prime_powers'] == [q for q, _ in P]
            and spectral['accepted_listed'] == 37043, 'V86 spectral proof binding')
    margins = ('minimum_omitted_lower_dyadic', 'minimum_listed_lower_dyadic', 'tail_margin_lower_dyadic')
    require(all(int(spectral[name][0]) > 0 for name in margins), 'positive V86 spectral margins')
    left, offsets, masses = block_geometry(table)
    supports = tuple((int(left[offsets[i]]), 1+int(left[offsets[i+1]-1])) for i in HEAVY)
    require(len(left) == 37043 and len(offsets) == 5158 and supports == HEAVY_SUPPORTS,
            'V86 block and exceptional geometry')
    return left, offsets, masses


def _local_caps(kernel, left, offsets, masses, ordinary, archived_units):
    values = {p: [] for p in PARITIES}
    trace_rows = 0
    if archived_units is not None:
        require(archived_units.keys() == PARITIES.keys() and all(len(v) == len(ordinary)
                and all(type(q) is int and q > 0 for q in v) for v in archived_units.values()),
                'archived local cap lattice')
    for index, i in enumerate(ordinary):
        j, k = offsets[i:i+2]
        cells, mass = left[j:k].tolist(), masses[j:k]
        trace = _endpoint((_arb(sum(mass))*(kernel.a/kernel.pi+8/(kernel.pi*cells[0]))).upper())
        for parity, sign in PARITIES.items():
            if archived_units is None:
                try:
                    ldlt, _ = certify_local_block(cells, mass, sign, kernel)
                except ArithmeticError:
                    ldlt = trace
                cap = F(_ceil(min(ldlt, trace)*LATTICE), LATTICE)
            else:
                cap = F(archived_units[parity][index], LATTICE)
                if cap < trace:
                    entries = [[kernel.signed(t, u, sign) for u in cells] for t in cells]
                    _local_pivot(entries, mass, cap-_variance(mass, kernel))
            trace_rows += cap >= trace
            values[parity].append(cap)
    return values, trace_rows


def _exceptional(kernel, groups, mixed):
    """Base-mass Λ and residual/F bounds in the G ⊕ G-perp splitting."""
    cells = [t for ts, _ in groups for t in ts]
    masses = [[_arb(m) for m in row] for _, row in groups]
    weights = [m for row in masses for m in row]
    totals = [sum(row, arb(0)) for row in masses]
    counts = np.cumsum([0, *(len(ts) for ts, _ in groups)]).tolist()
    covariances = [trace_covariance(ts, ms, kernel) for ts, ms in groups]
    bounds = {}
    for parity, sign in PARITIES.items():
        means = [[kernel.signed(t, u, sign) for u in cells] for t in cells]
        columns = [[sum((row[k]*weights[k] for k in range(lo, hi)), arb(0))/total.sqrt()
                    for row in means] for lo, hi, total in zip(counts[:-1], counts[1:], totals, strict=True)]
        rayleigh_lower, rayleigh_upper, residual, f_cell_square = [], [], [], arb(0)
        for i, (lo, hi, mt) in enumerate(zip(counts[:-1], counts[1:], totals, strict=True)):
            rayleigh = sum((weights[j]*columns[i][j] for j in range(lo, hi)), arb(0))/mt.sqrt()
            trace = sum((weights[j]*means[j][j] for j in range(lo, hi)), arb(0))
            rayleigh_lower.append(_endpoint(rayleigh.lower()))
            rayleigh_upper.append(_endpoint(rayleigh.upper()))
            residual.append(_endpoint((trace-rayleigh).upper())+covariances[i][parity])
            for col in columns:
                avg = sum((weights[j]*col[j] for j in range(lo, hi)), arb(0))/mt
                f_cell_square += sum((weights[j]*(col[j]-avg)**2 for j in range(lo, hi)), arb(0))
        row_cross = [sum(F(int(z))*PHASE_UNIT for z in row) for row in mixed]
        lam = min(a-b for a, b in zip(rayleigh_lower, row_cross, strict=True))
        lam_upper = max(a+b for a, b in zip(rayleigh_upper, row_cross, strict=True))
        r = max(a+b for a, b in zip(residual, row_cross, strict=True))
        require(lam > 0 and r > 0, 'positive exceptional Gram floor and residual bound')
        covariance = sum(v[parity] for v in covariances)
        f_square = _endpoint(f_cell_square.upper())+lam_upper*covariance
        bounds[parity] = {'lambda': lam, 'r': r, 'f_squared': min(r/lam, f_square/lam**2),
                          'rayleigh': rayleigh_lower, 'local_residual': residual,
                          'cell_covariance_upper': covariance}
    return bounds


def _centered_mixed(width, left, offsets, masses, matrix, ordinary, factors):
    """Uncompressed mixed norms B² and centered B_perp² at heavy α=1."""
    block_mass = [sum(masses[i:j]) for i, j in zip(offsets[:-1], offsets[1:], strict=True)]
    endpoints = [(int(left[i]), int(left[j-1])+1) for i, j in zip(offsets[:-1], offsets[1:], strict=True)]
    square, centered = F(0), 0
    for i in HEAVY:
        lo, hi = offsets[i:i+2]
        mx = block_mass[i]
        ticks = [F(2*int(t)+1, 32) for t in left[lo:hi]]
        means = sum(t*m for t, m in zip(ticks, masses[lo:hi], strict=True))/mx
        variance = sum((t-means)**2*m for t, m in zip(ticks, masses[lo:hi], strict=True))/mx+F(1, 3072)
        li, ri = endpoints[i]
        for j, k in zip(ordinary, factors, strict=True):
            lj, rj = endpoints[j]
            difference, reflection = F(max(li-rj, lj-ri), 16), F(li+lj, 16)
            require(difference > 0, 'disjoint exceptional and ordinary blocks')
            derivative = (width*(1/difference+1/reflection)+1/difference**2+1/reflection**2)/PI_LO
            coarse = (int(matrix[i, j])*PHASE_UNIT)**2
            alpha_y = F(k, k-1)
            square += alpha_y*coarse
            # The variance identity bounds the centered kernel for each fixed
            # ordinary frequency. Both bounds hold on every mixed pair.
            centered += _ceil(LATTICE*alpha_y*min(coarse, mx*block_mass[j]*variance*derivative**2))
    return square, F(centered, LATTICE)


def _summarize_cap(parities):
    cap = max(F(row['cap_exact']) for row in parities.values())
    return {'c_exact': str(cap), 'millionth_upper': str(F(_ceil(cap*10**6), 10**6)),
            'parities': parities, 'target_196_passed': cap <= TARGET, 'positive_reserve': cap < 2}


def _rank_three(light, exceptional, b_square, centered_square, alpha):
    parities = {}
    for parity, raw in exceptional.items():
        r, lam = alpha*raw['r'], alpha*raw['lambda']
        b_factor = b_square*(1+raw['r']/raw['lambda'])
        centered = (_sqrt_upper(centered_square)+_sqrt_upper(b_square*raw['f_squared']))**2
        mixed = alpha*min(b_factor, centered)
        result = _cap(r, light[parity], mixed)
        parities[parity] = {'cap_exact': str(result), 'lambda_lower_exact': str(lam),
                            'residual_upper_exact': str(r), 'mixed_squared_upper_exact': str(mixed),
                            'mixed_method': 'centered' if centered < b_factor else 'factor'}
    return _summarize_cap(parities)


def _cell_mean_trials(light, exceptional):
    records = []
    for k in CELL_MEAN_FACTORS:
        alpha = k/(k-1)
        parities = {}
        for parity, raw in exceptional.items():
            residual = alpha*raw['cell_covariance_upper']
            parities[parity] = {'cap_exact': str(light[parity]+residual), 'residual_upper_exact': str(residual)}
        records.append({'heavy_young_factor_exact': str(k), **_summarize_cap(parities)})
    return records


def _partition_costs(groups, kernel):
    """Directed covariance cost for each contiguous exceptional row segment."""
    costs = []
    for cells, masses in groups:
        m = list(map(_arb, masses))
        per_cell = [trace_covariance([t], [w], kernel) for t, w in zip(cells, masses, strict=True)]
        means = {p: [[kernel.signed(t, u, s) for u in cells] for t in cells] for p, s in PARITIES.items()}
        trace_up = {p: [_endpoint((v*means[p][j][j]).upper())+per_cell[j][p] for j, v in enumerate(m)]
                    for p in PARITIES}
        endpoints = []
        for stop in range(1, len(cells)+1):
            available = []
            for start in range(stop):
                mass = sum(m[start:stop], arb(0))
                bounds = []
                for p in PARITIES:
                    value = sum((m[i]*m[j]*means[p][i][j] for i in range(start, stop)
                                 for j in range(start, stop)), arb(0))/mass
                    bounds.append(sum(trace_up[p][start:stop])-_endpoint(value.lower()))
                upper = max(bounds)
                require(upper > 0, 'positive grouped covariance trace')
                available.append(_ceil(upper*LATTICE))
            endpoints.append(available)
        costs.append(endpoints)
    return costs


def partition_frontier(costs):
    """Minimize the sum of covariance bounds at each number of directions."""
    frontier = {0: (0, ())}
    for block, endpoint_rows in zip(HEAVY, costs, strict=True):
        prefix = [frontier]
        for stop, possible in enumerate(endpoint_rows, 1):
            current = {}
            for start, extra in enumerate(possible):
                for dimension, (old, segments) in prefix[start].items():
                    adjusted = old+extra, (*segments, (block, start, stop))
                    key = dimension+1
                    if key not in current or adjusted < current[key]:
                        current[key] = adjusted
            prefix.append(current)
        frontier = prefix[-1]
    return frontier


def _grouped_mean_trials(light, frontier):
    records = []
    c_light = max(light.values())
    for k in CELL_MEAN_FACTORS:
        alpha = k/(k-1)
        options = sorted(frontier.items())
        passing = next((item for item in options if c_light+alpha*F(item[1][0], LATTICE) <= TARGET), None)
        if passing is None:
            passing = min(options, key=lambda item: (item[1][0], item[0]))
        rank, (units, pieces) = passing
        residual = alpha*F(units, LATTICE)
        caps = {p: {'cap_exact': str(c+residual), 'residual_upper_exact': str(residual)} for p, c in light.items()}
        records.append({'heavy_young_factor_exact': str(k), 'extra_dimension_upper_per_parity': rank,
                        'pieces_block_and_local_cell_offsets': [list(piece) for piece in pieces],
                        **_summarize_cap(caps)})
    return records


def run(table, certificate, archive=None):
    left, offsets, masses = check_input(table, certificate)
    width = trial_width()
    ordinary = [i for i in range(len(offsets)-1) if i not in HEAVY]
    with ctx.workprec(192):
        kernel = CellMeanKernel(width)
        archived_units = archive['ordinary_local_caps_units_2pow50'] if archive is not None else None
        ordinary_caps, trace_rows = _local_caps(kernel, left, offsets, masses, ordinary, archived_units)
        cross = cross_bounds(left, offsets, masses, width)
        groups = [(left[offsets[i]:offsets[i+1]].tolist(), masses[offsets[i]:offsets[i+1]]) for i in HEAVY]
        exceptional = _exceptional(kernel, groups, cross[np.ix_(HEAVY, HEAVY)])
        frontier = partition_frontier(_partition_costs(groups, kernel))
    factors = _adaptive_factors([max(ds) for ds in zip(*ordinary_caps.values(), strict=True)], ORDINARY_TARGET)
    light_cross = cross[np.ix_(ordinary, ordinary)]
    if archive is None:
        rounded = light_cross.astype(float)*float(PHASE_UNIT)
        weights = {p: _propose_weights(rounded, local, factors, iterations=240) for p, local in ordinary_caps.items()}
        del rounded
    else:
        weights = archive['ordinary_schur_weights']
        require(weights.keys() == PARITIES.keys() and all(len(w) == len(ordinary)
                and all(type(v) is int and 0 < v <= 2**48 for v in w) for w in weights.values()),
                'archived positive integer Schur weights')
    light = {p: exact_schur(light_cross, local, factors, weights[p])[0] for p, local in ordinary_caps.items()}
    b_square, centered_square = _centered_mixed(width, left, offsets, masses, cross, ordinary, factors)
    trials = [{'heavy_young_factor_exact': str(k), **_rank_three(light, exceptional, b_square, centered_square, k/(k-1))}
              for k in HEAVY_FACTORS]
    many_directions = _cell_mean_trials(light, exceptional)
    grouped = _grouped_mean_trials(light, frontier)
    selected = next((row for row in trials if row['target_196_passed']), None)
    many_selected = next((row for row in many_directions if row['target_196_passed']), None)
    require(hashlib.sha256(Path(table).read_bytes()).hexdigest() == TABLE_SHA, 'unchanged table')
    return {'schema': 'NUMERIA.P93V87.RANK_THREE_LOCALIZATION.1', 'table_sha256': TABLE_SHA,
            'spectral_sha256': SPECTRAL_SHA, 'width_exact': str(width), 'cells': len(left),
            'blocks': len(offsets)-1, 'trace_certified_ordinary_rows': trace_rows, 'exceptional_blocks': list(HEAVY),
            'exceptional_supports_units16': [list(pair) for pair in HEAVY_SUPPORTS],
            'ordinary_adaptive_target_exact': str(ORDINARY_TARGET), 'ordinary_young_factors': factors,
            'ordinary_local_caps_units_2pow50': {p: [int(x*LATTICE) for x in v] for p, v in ordinary_caps.items()},
            'ordinary_schur_weights': weights, 'ordinary_caps_exact': {p: str(v) for p, v in light.items()},
            'mixed_base_squared_upper_exact': str(b_square), 'mixed_centered_squared_upper_exact': str(centered_square),
            'exceptional_base': {p: {k: str(v) if isinstance(v, F) else list(map(str, v)) for k, v in rec.items()}
                                 for p, rec in exceptional.items()},
            'trials': trials, 'selected': selected, 'extra_dimension_upper_per_parity': len(HEAVY),
            'cell_mean_trials': many_directions, 'cell_mean_selected': many_selected,
            'cell_mean_extra_dimension_upper_per_parity': sum(len(cells) for cells, _ in groups),
            'grouped_mean_trials': grouped,
            'exact_exceptional_exterior_only': _rank_three(light, exceptional, b_square, centered_square, F(1)),
            'exact_exceptional_head_cross_pending': True,
            'positive_reserve_proven': any(row['positive_reserve'] for row in [*trials, *many_directions]),
            'head_certified': False, 'crossing_certified': False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('table', type=Path)
    parser.add_argument('certificate', type=Path)
    command = parser.add_mutually_exclusive_group(required=True)
    command.add_argument('--out', type=Path)
    command.add_argument('--verify', type=Path)
    args = parser.parse_args()
    archive = json.loads(args.verify.read_text()) if args.verify else None
    result = run(args.table, args.certificate, archive)
    if args.verify:
        require(result == archive, 'rank-three localization certificate replay')
        print(f'Verified {args.verify}')
    else:
        args.out.write_text(json.dumps(result, separators=(',', ':'))+'\n')


if __name__ == '__main__':
    main()
