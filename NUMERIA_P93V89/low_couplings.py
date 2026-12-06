"""Directed low-symbol compression on the twelve Q600 moment directions."""

import argparse
from fractions import Fraction as F
from math import factorial
import json
from pathlib import Path

from flint import acb, arb, arb_mat, ctx

from NUMERIA_P93V40.bessel_energy import bessels_at_point
from NUMERIA_P93V40.edge_sinc import endpoint_coefficients
from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V85.prime23 import (
    A_HI, LOCAL_MODES, OMEGA, PANELS, T, ball, check, endpoint, prime_terms,
    quadrature, scalar_budget, schur_budget,
)
from NUMERIA_P93V87.enriched import edge_action
from NUMERIA_P93V88.gram import gram_floor, identity, matrix_bounds, source

from .provenance import enclosure, read_gram


SIZE = 12
ORDER = 48
MIXED_ORDER = 64
NRECIP = 12
LAST = 2*LOCAL_MODES-1
BITS = 192
ROOT = Path(__file__).resolve().parents[1]


def inverse_bases(data):
    bases = []
    for p, row in enumerate(data['parities']):
        sector = row['projected'][0]
        check(row['parity'] == p and sector['removed_legendre_modes'] == LOCAL_MODES,
              'authenticated Q600 Gram basis')
        g = arb_mat([[enclosure(value) for value in line] for line in sector['gram_intervals']])
        lower, floor, _ = gram_floor(g)
        check(floor > 0, 'positive Q600 Gram floor')
        bases.append(lower.solve(identity(SIZE)))
    check(len(bases) == 2, 'complete even and odd Q600 Gram')
    return bases


def projected_kernel(a, t, u, b, c, parity):
    """Tail of the parity reproducing kernel (noncoincident t and u only)."""
    jt, kt = b
    ju, ku = c
    check(t > u and u >= 0, 'separated positive frequencies')
    # Christoffel--Darboux from the spherical Bessel three-term recurrence.
    delta = (jt*ku-kt*ju)/(u-t)
    reflection = (jt*ku+kt*ju)/(u+t)
    return a*a*t*u*(delta+(-1)**parity*reflection)/arb.pi()


class ReciprocalMoments:
    def __init__(self, group, atom_pairs):
        self.mid = ball(group['mid'])
        radius = (group['right']-group['left'])/2
        distance = group['mid']-T
        check(0 < radius < distance, 'source block separated from low frequencies')
        ratio = radius/distance
        self.errors = []
        self.series = []
        self.interpolation = [ball(e) for e in group['errors']]
        for weights in group['weights']:
            row, errors = [], []
            for component in (0, 1):
                values = [ball(w*t)*b[component]
                          for w, t, b in zip(weights, group['nodes'], atom_pairs, strict=True)]
                base = sum((abs(v) for v in values), arb(0))
                errors.append((base*ball(ratio**NRECIP/(distance*(1-ratio)))).upper())
                row.append([
                    sum((v*ball((group['mid']-t)**k) for v, t in zip(values, group['nodes'], strict=True)), arb(0))
                    for k in range(NRECIP)
                ])
            self.series.append(row)
            self.errors.append(errors)

    def pair(self, frequency, bessel):
        inverse_minus = 1/(self.mid-frequency)
        inverse_plus = 1/(self.mid+frequency)
        ju, ku = bessel
        even, odd = [], []
        for row, err in zip(self.series, self.errors, strict=True):
            sums = []
            for coefficients, radius in zip(row, err, strict=True):
                terms = []
                for inv in (inverse_minus, inverse_plus):
                    value = arb(0)
                    for coef in reversed(coefficients):
                        value = value*inv+coef
                    terms.append(value*inv+arb(0, radius))
                sums.append(terms)
            minus = -ku*sums[0][0]+ju*sums[1][0]
            plus = ku*sums[0][1]+ju*sums[1][1]
            even.append(minus+plus)
            odd.append(minus-plus)
        return even, odd


def prepare_groups(a, groups, width):
    """Bessel source samples and exact rank-one edge actions, per raw basis."""
    degree = LAST+2
    norms = [(-1)**(n//2)*(2*a*(2*n+1)/arb.pi()).sqrt() for n in range(degree)]
    edge_legs = endpoint_coefficients(LOCAL_MODES, width=width, omega=OMEGA)
    e_norm = (arb(OMEGA)/arb.pi()).sqrt().upper()
    summaries, edge_columns = [], [[], []]
    for group in groups:
        atom_pairs = []
        actions = [[], []]
        for t in group['nodes']:
            ft = ball(t)
            x = a*ft
            values = bessels_at_point(x.mid(), LAST+1)
            rad = arb(0, (x.rad()/2).upper())
            atom_pairs.append(tuple(values[n]+rad for n in (LAST, LAST+1)))
            atom_edges = edge_action(a, ft, arb(OMEGA))
            for p in (0, 1):
                head = sum((norms[n]*(values[n]+rad)*e
                            for n, e in zip(range(p, LAST+1, 2), edge_legs[p], strict=True)), arb(0))
                actions[p].append(atom_edges[p]-head)
        for p in (0, 1):
            for weights, error in zip(group['weights'], group['errors'], strict=True):
                value = sum((ball(w)*z for w, z in zip(weights, actions[p], strict=True)), arb(0))
                edge_columns[p].append(value+arb(0, (ball(error)*e_norm).upper()))
        summaries.append(ReciprocalMoments(group, atom_pairs))
    return summaries, edge_columns


def evaluate(a, frequency, bessel, groups):
    scale = a*a*frequency/arb.pi()
    hilbert = (2*a/arb.pi()).sqrt()
    output = [[], []]
    for group in groups:
        both = group.pair(frequency, bessel)
        for p in (0, 1):
            output[p].extend(scale*value+arb(0, (hilbert*err).upper())
                             for value, err in zip(both[p], group.interpolation, strict=True))
    return output


def boundary_bessels(a, frequency):
    x = a*frequency
    if x < 780:
        # Rodrigues integral gives |j_n(x)| <= x^n/(2n+1)!!.
        disk = (x**LAST*ball(F(2**LAST*factorial(LAST), factorial(2*LAST+1)))).upper()
        return arb(0, disk), arb(0, (disk*x/(2*LAST+3)).upper())
    js = bessels_at_point(x.mid(), LAST+1)
    error = arb(0, (x.rad()/2).upper())
    return js[LAST]+error, js[LAST+1]+error


def regular_matrix(a, groups, terms, order=ORDER, square_shifted_symbol=False):
    pi = arb.pi()
    log_pi = pi.log()
    nodes = [arb.legendre_p_root(order, index, weight=True) for index in range(order)]
    sums = [[[arb(0) for _ in range(i+1)] for i in range(SIZE)] for _ in range(2)]
    for left, right in PANELS:
        mid, half = ball((right+left)/2), ball((right-left)/2)
        for node, weight in nodes:
            u = mid+half*node
            multiplier = acb(arb(1)/4, u/2).digamma().real-log_pi-2
            multiplier -= sum((c*(f*u).cos() for f, c in terms), arb(0))
            if square_shifted_symbol:
                multiplier = multiplier**2
            scale = half*weight*multiplier
            both = evaluate(a, u, boundary_bessels(a, u), groups)
            for values, accum in zip(both, sums, strict=True):
                for i, x in enumerate(values):
                    row = accum[i]
                    ax = scale*x
                    for j in range(i+1):
                        row[j] += ax*values[j]
    return [arb_mat([[accum[max(i, j)][min(i, j)] for j in range(SIZE)]
                     for i in range(SIZE)]) for accum in sums]


def remainder(terms):
    verified = quadrature(terms)
    small, large = map(int, verified['adopted_integrand_envelopes_near_far'])
    return F(16, 3*4**(2*ORDER))*(16*small+(T-16)*large)


def mixed_remainder(terms):
    verified = quadrature(terms)
    small, large = map(int, verified['adopted_integrand_envelopes_near_far'])
    # On every ellipse the shifted digamma arguments have real floor
    # 17/128 and modulus below 5000. The far recurrence adds at most 16/7.
    # Binet bounds the archimedean part including log(pi)+2 by 27.
    x, pi = arb(17)/128, arb.pi()
    arch = arb(5000).log()+pi/2+1/(2*x)+1/(12*x*x)+arb(16)/7+pi.log()+2
    check(arch < 27, 'uniform archimedean envelope for squared symbol')
    for y, cap in ((F(15, 64), 100), (15, 10**21)):
        check(27+sum((c*(f*ball(y)).cosh() for f, c in terms), arb(0)) < cap,
              'squared-symbol envelope')
    return F(16, 3*4**(2*MIXED_ORDER))*(16*small*100+(T-16)*large*10**21)


def norm_upper(matrix):
    return max(sum((abs(matrix[i, j]).upper() for j in range(matrix.ncols())), arb(0)).upper()
               for i in range(matrix.nrows()))


def run():
    data = read_gram()
    width, sources = source()
    check(width == F(data['width_exact']), 'exact authenticated width')
    moments = json.loads((ROOT/'NUMERIA_P93V87'/'moment_budget.json').read_text())
    cap = F(moments['trials'][-1]['global_exterior_cap_upper_exact'])
    with ctx.workprec(512):
        terms = prime_terms()
        _, gamma, epsilon = scalar_budget(width, terms)
        outer = schur_budget(endpoint(gamma), endpoint(epsilon), cap)
        rem = remainder(terms)
    with ctx.workprec(BITS):
        a = ball(width)
        inverse = inverse_bases(data)
        groups, edges = prepare_groups(a, sources, width)
        matrices = regular_matrix(a, groups, prime_terms())
        # e^a<5 and 2a<16/5 give ||Q600 P_parity exp(x/2)||² <16/1200!².
        check(ball(A_HI).exp() < 5 and A_HI < F(8, 5), 'pole Taylor assumptions')
        pole = F(32, factorial(2*LOCAL_MODES)**2)
        sectors = []
        for p in (0, 1):
            q = inverse[p]
            m = q*matrices[p]*q.transpose()
            e = q*arb_mat(SIZE, 1, edges[p])
            rank_one = gamma*e*e.transpose()
            sectors.append({
                'parity': p,
                'regular_matrix_without_analytic_remainder_dyadic_intervals': matrix_bounds(m),
                'regular_matrix_row_sum_bound_with_remainder_dyadic': dyadic((norm_upper(m)+ball(SIZE*rem)).upper()),
                'right_edge_actions_dyadic_intervals': matrix_bounds(e),
                'edge_debit_dyadic_intervals': matrix_bounds(rank_one),
                'edge_debit_norm_upper_dyadic': dyadic(norm_upper(rank_one)),
                'pole_sign': (-1)**p,
                'pole_norm_upper_dyadic': dyadic(ball(pole).upper()),
            })
    return {
        'schema': 'NUMERIA.P93V89.Q600_LOW_COUPLINGS.1',
        'width_exact': str(width), 'discarded_legendre_modes_per_parity': LOCAL_MODES,
        'orthonormalized_moment_dimension': SIZE, 'quadrature_order': ORDER,
        'panel_count': len(PANELS), 'arb_precision_bits': BITS,
        'regular_per_entry_analytic_remainder_exact': str(rem),
        'regular_operator_analytic_remainder_exact': str(SIZE*rem),
        'scalar_edge_epsilon_upper_dyadic': dyadic(epsilon),
        'conditional_outer_schur_debit_upper_dyadic': outer['total_schur_norm_debit_upper_dyadic'],
        'exterior_localization_cap_assumed_exact': str(cap), 'parities': sectors,
        'scope': 'low symbol and edge matrices on the exact Q600 moment space, signed pole bound and outer Schur budget',
        'full_head_mounted': False, 'crossing_certified': False,
    }


def run_mixed():
    data = read_gram()
    width, sources = source()
    check(width == F(data['width_exact']), 'exact authenticated width')
    with ctx.workprec(BITS):
        a, terms = ball(width), prime_terms()
        rem = mixed_remainder(terms)
        inverse = inverse_bases(data)
        groups, _ = prepare_groups(a, sources, width)
        matrices = regular_matrix(a, groups, terms, MIXED_ORDER, True)
        sectors = []
        for p, (q, raw) in enumerate(zip(inverse, matrices, strict=True)):
            m = q*raw*q.transpose()
            trial = ball(SIZE*rem)
            bound = (norm_upper(m)+trial).sqrt().upper()
            sectors.append({'parity': p,
                            'squared_symbol_gram_before_analytic_expansion_dyadic_intervals': matrix_bounds(m),
                            'cross_operator_norm_upper_dyadic': dyadic(bound)})
    return {
        'schema': 'NUMERIA.P93V89.Q600_LOW_MIXED_LOEWNER.1', 'width_exact': str(width),
        'moment_dimension': SIZE, 'quadrature_order': MIXED_ORDER, 'panel_count': len(PANELS),
        'squared_symbol_gram_operator_analytic_remainder_exact': str(SIZE*rem),
        'parities': sectors,
        'scope': 'for any target orthogonal projection, C*C bounded by this squared-symbol Gram plus analytic remainder',
        'crossing_certified': False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    command = parser.add_mutually_exclusive_group(required=True)
    command.add_argument('--out', type=Path)
    command.add_argument('--verify', type=Path)
    command.add_argument('--mixed-out', type=Path)
    command.add_argument('--mixed-verify', type=Path)
    args = parser.parse_args()
    result = run_mixed() if args.mixed_out or args.mixed_verify else run()
    replay = args.verify or args.mixed_verify
    if replay:
        check(result == json.loads(replay.read_text()), 'low coupling certificate differs')
        print(f'Verified {replay}')
    else:
        (args.out or args.mixed_out).write_text(json.dumps(result, separators=(',', ':'))+'\n')


if __name__ == '__main__':
    main()
