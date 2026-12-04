"""Directed prime-23 scalar preflight and projected deficit obstruction."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from flint import acb, arb, ctx

from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V76.stability import amp_upper, log


BITS = 512
PRIME_TERMS = (
    (2, 2), (3, 3), (4, 2), (5, 5), (7, 7), (8, 2),
    (9, 3), (11, 11), (13, 13), (16, 2), (17, 17), (19, 19),
)
A_LO, A_HI = F(1567, 1000), F(1568, 1000)
ETA = F(8, 15)
T, STOP, OMEGA = 4500, 21_000_000, 150_000_000
MODES, LOCAL_MODES, SYMBOL_CAP = 3675, 600, 21
PANELS = tuple((F(i, 4), F(i + 1, 4)) for i in range(64)) + tuple(
    (F(i), F(min(i + 16, T))) for i in range(16, T, 16)
)
BANDS = (0, 500, 1000, 2000, 3000, 4000, 4250, T)
RHOS = tuple(map(F, ('18', '9', '9/2', '11/4', '7/4', '8/5', '4/3')))
WITNESS_LEFT, WITNESS_RIGHT, WITNESS_GRID = F(84258, 16), F(84276, 16), 256


def check(statement, message):
    if not statement:
        raise ArithmeticError(message)


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def endpoint(value):
    mantissa, exponent = value.man_exp()
    return int(mantissa) * F(2)**int(exponent)


def trial_width():
    lower, upper = log(23)
    scale = 10**90
    target = (upper/2 + F(1, 4*10**76))*scale
    width = F(-(-target.numerator//target.denominator), scale)
    check(A_LO < width < A_HI and upper < 2*width < log(25)[0]
          and 2*width-lower < F(1, 10**76), 'rational prime-23 activation')
    return width


def prime_terms():
    return tuple((arb(q).log(), 2*arb(p).log()/arb(q).sqrt()) for q, p in PRIME_TERMS)


def binet_margin(t, mass):
    t = arb(t)
    return (t/(2*arb.pi())).log() - 2/t**2 - 1/(3*t) - mass - 2


def scalar_budget(width, terms):
    pi = arb.pi()
    mass = sum((coefficient for _, coefficient in terms), arb(0))
    kappa = arb(23).log()/arb(23).sqrt()
    charge = kappa*(1+1/ball(ETA))
    old = binet_margin(50_000_000, mass)-charge
    edge = binet_margin(OMEGA, mass)-charge
    high = binet_margin(STOP, mass)
    check(old < 0 and edge > 0 and high > 0, 'edge absorption or eventual no-deficit tail')

    # Recompute both positive Binet signs using a rational-only log series.
    rational_mass = sum(2*amp_upper(q, p) for q, p in PRIME_TERMS)

    def rational_margin(t):
        return log(F(7*t, 44))[0] - F(2, t*t) - F(1, 3*t) - rational_mass - 2

    check(pi < ball(F(22, 7)), 'rational pi upper')
    check(rational_margin(STOP) > F(1, 200), 'rational confirmation of table stop')
    check(rational_margin(OMEGA)-amp_upper(23, 23)*(1+1/ETA) > F(9, 100),
          'rational confirmation of edge absorption')
    delta = 2*ball(width)-arb(23).log()
    gamma = 4*kappa*(1+ball(ETA))*delta
    epsilon = gamma*delta**2*arb(OMEGA)**3/(9*pi)
    check(delta > 0 and gamma > 0 and epsilon > 0, 'positive directed edge regime')

    # Re psi(1/4+it/2) increases on t>=0 by its partial fraction series.
    low_negative = -(arb(1)/4).digamma()+pi.log()+2+mass
    low_positive = acb(arb(1)/4, arb(T)/2).digamma().real-pi.log()-2+mass
    check(low_negative < SYMBOL_CAP and low_positive < SYMBOL_CAP, 'low symbol cap')
    return {
        'beta': 2, 'regular_prime_mass_upper_dyadic': dyadic(mass.upper()),
        'table_start': T, 'proposed_table_stop': STOP,
        'eventual_no_deficit_margin_lower_dyadic': dyadic(high.lower()),
        'edge_frequency_cutoff': OMEGA, 'edge_young_eta_exact': str(ETA),
        'edge_binet_margin_lower_dyadic': dyadic(edge.lower()),
        'old_50000000_cutoff_margin_upper_dyadic': dyadic(old.upper()),
        'edge_delta_lower_dyadic': dyadic(delta.lower()),
        'edge_delta_upper_dyadic': dyadic(delta.upper()),
        'edge_gamma_upper_dyadic': dyadic(gamma.upper()),
        'edge_epsilon_upper_dyadic': dyadic(epsilon.upper()),
        'symbol_absolute_cap_below_table_start': SYMBOL_CAP,
        'rational_crosscheck_table_margin_gt_exact': '1/200',
        'rational_crosscheck_edge_margin_gt_exact': '9/100',
    }, gamma.upper(), epsilon.upper()


def quadrature(terms):
    check(len(PANELS) == 345 and PANELS[0][0] == 0 and PANELS[-1][1] == T
          and all(a[1] == b[0] for a, b in zip(PANELS, PANELS[1:])), 'complete panel schedule')
    pi = arb.pi()
    total_error, worst = F(0), [arb(0), arb(0)]
    envelopes, counts = (100, 10**41), [0, 0]
    for left, right in PANELS:
        length = right-left
        height, rim = 15*length/16, 9*length/16
        family = int(left >= 16)
        shift = 8*family
        real_min = F(1, 4)+shift-height/2
        modulus_max = F(1, 4)+shift+(right+rim+height)/2
        check(real_min > 0 and length > 0 and (not shift or left > rim), 'ellipse avoids digamma poles')
        x, y = ball(real_min), ball(height)
        log_abs = max(ball(modulus_max).log().upper(), (-x.log()).upper())+pi/2
        recurrence = ball(2*shift/(left-rim)) if shift else arb(0)
        digamma_abs = log_abs + 1/(2*x) + 1/(12*x*x) + recurrence
        trig_abs = sum((c*(w*y).cosh() for w, c in terms), arb(0))
        # Fourier–Legendre factors each obey sqrt(2a)*exp(a*|Im z|).
        integrand = 2*ball(A_HI)*(2*ball(A_HI)*y).exp()*(digamma_abs+pi.log()+2+trig_abs)/pi
        check(integrand < envelopes[family], f'quadrature envelope {left}..{right}')
        worst[family] = max(worst[family], integrand.upper())
        counts[family] += 1
        # Both integration and the positive GL120 rule act on the Chebyshev tail.
        total_error += 16*length*envelopes[family]/(3*4**240)
    return {'order': 120, 'bernstein_rho': 4, 'panel_counts_near_far': counts,
            'adopted_integrand_envelopes_near_far': [str(x) for x in envelopes],
            'integrand_modulus_upper_dyadics_near_far': [dyadic(x) for x in worst],
            'entry_error_upper_exact': str(total_error),
            'operator_norm_error_upper_exact': str(MODES*total_error)}


def concentration(left, right, rho):
    d = rho-1/rho
    length = min(F(right-left), 1/(A_LO*d))
    prefactor = ball(8*A_HI*length*rho**(-4*MODES)/(1-1/rho)**2)
    enclosure = prefactor*ball(A_HI*right*d).exp()/arb.pi()
    # Avoid unwieldy exact denominators for bounds that are already negligible.
    return max(F(2)**-600, endpoint(enclosure.upper()))


def schur_budget(gamma, epsilon, assumed_cap):
    c = F(assumed_cap)
    if not 0 < c < 2:
        raise ValueError('the assumed localization cap must be strictly between 0 and 2')
    edge_squared = 48_000_000
    check(arb(OMEGA)/arb.pi() < edge_squared, 'edge evaluation norm')
    check(ball(A_HI).exp() < 5 and A_HI < F(8, 5), 'pole Taylor norm')
    g = concentration(0, T, RHOS[-1])
    # r=2N Taylor truncation: ||Q v||² < 16/(r!)² and ||v||²<5.
    # r!≥2^(r−1). This coarse replacement is ample at N=3675.
    factorial_floor = F(2)**(2*MODES-1)
    pole_tail = F(32)/factorial_floor**2
    pole_cross_squared = F(18)**2/factorial_floor**2
    mu = 2-c-SYMBOL_CAP*g-pole_tail-gamma*edge_squared-epsilon
    check(mu > 0, 'conditional outer tail floor')
    small = F(1, 1024)
    weights = (small,)*6+(1-8*small,)
    rows, coefficients = [], []
    for left, right, rho, weight in zip(BANDS[:-1], BANDS[1:], RHOS, weights, strict=True):
        gi = concentration(left, right, rho)
        coefficients.append(SYMBOL_CAP**2*gi/(weight*mu))
        rows.append({'left': left, 'right': right, 'rho_exact': str(rho),
                     'concentration_upper_exact': str(gi), 'young_weight_exact': str(weight)})
    pole = pole_cross_squared/(small*mu)
    edge = gamma**2*edge_squared**2/(small*mu)
    schur = max(coefficients)+pole+edge
    tau = (ball(schur/mu)).sqrt().upper()
    check(g < F(1, 10**46) and tau < ball(F(1, 10**19)), 'candidate Schur concentration target')
    return {'scope': 'conditional on certified localization with this cap and positive full heads',
            'assumed_localization_cap_exact': str(c), 'cut_per_parity': MODES,
            'bands': rows, 'total_concentration_upper_exact': str(g),
            'edge_evaluation_norm_squared_upper': edge_squared,
            'tail_floor_lower_dyadic': dyadic(ball(mu).lower()),
            'max_band_schur_coefficient_upper_dyadic': dyadic(ball(max(coefficients)).upper()),
            'total_schur_norm_debit_upper_dyadic': dyadic(ball(schur).upper()),
            'elimination_norm_upper_dyadic': dyadic(tau),
            'bridge_factor_lower_dyadic': dyadic((1/(1+tau)**2).lower())}


def witness_projection(a, pi, left, h, masses, mass):
    """Compute the removed mode contribution to the Gram Rayleigh quotient."""
    totals = [arb(0) for _ in range(2*LOCAL_MODES)]
    square_totals = [arb(0) for _ in totals]
    for offset, weight in masses:
        if not weight:
            continue
        x = a*ball(left+offset)
        sine, cosine = x.sin_cos()
        reciprocal = 1/x
        previous = sine*reciprocal
        current = (previous-cosine)*reciprocal
        m = ball(weight)
        totals[0] += m*previous
        totals[1] += m*current
        square_totals[0] += m*previous**2
        square_totals[1] += m*current**2
        for n in range(1, len(totals)-1):
            previous, current = current, (2*n+1)*reciprocal*current-previous
            totals[n+1] += m*current
            square_totals[n+1] += m*current**2

    # Each unit-norm Fourier–Legendre coefficient divided by sqrt(pi)
    # has second derivative bounded by a² sqrt(2a/pi). Midpoint integration
    # has error at most this bound times h²/24 for each cell average.
    vector_error = ball(mass*h*h/24)*a*a*(2*a*LOCAL_MODES/pi).sqrt()
    result, traces = {}, {}
    for parity, label in enumerate(('even', 'odd')):
        modes = range(parity, len(totals), 2)
        norms = [2*a*(2*n+1)/pi for n in modes]
        norm_squared = sum((c*totals[n]**2 for n, c in zip(modes, norms, strict=True)), arb(0))
        debit = (norm_squared.sqrt()+vector_error)**2/ball(mass)
        result[label] = debit.upper()
        # Jensen bounds each cell integral of the squared coefficient from
        # below by its mass times the squared cell-average coefficient.
        trace_midpoint = sum((c*square_totals[n] for n, c in zip(modes, norms, strict=True)), arb(0))
        trace_root = trace_midpoint.sqrt()-vector_error/ball(mass).sqrt()
        check(trace_root > 0, 'trace of first 600 projected deficit modes')
        traces[label] = (trace_root**2).lower()
    return result, vector_error.upper(), traces


def deficit_witness(width, terms):
    """Lower-bound the raw and Q_600-compressed deficit norms in both parities."""
    a, p = ball(width), arb.pi()
    left, right = WITNESS_LEFT, WITNESS_RIGHT
    h = F(1, WITNESS_GRID)
    curvature = sum((c*w*w for w, c in terms), arb(0))
    arch_lower = acb(arb(1)/4, ball(left)/2).digamma().real-p.log()
    arch_upper = acb(arb(1)/4, ball(right)/2).digamma().real-p.log()
    masses = []
    upper_mass = F(0)
    for j in range(int(left/h), int(right/h)):
        midpoint = j*h+h/2
        center, slope = arb(0), arb(0)
        for w, c in terms:
            sine, cosine = (w*ball(midpoint)).sin_cos()
            center += c*cosine
            slope += c*w*sine
        variation = abs(slope)*ball(h/2)+curvature*ball(h*h/8)
        lower = 10**6*endpoint((2-arch_upper+center-variation).lower())
        upper = 10**6*endpoint((2-arch_lower+center+variation).upper())
        masses.append((midpoint-left, max(0, lower.numerator//lower.denominator)*h/10**6))
        upper_mass += max(0, -(-upper.numerator//upper.denominator))*h/10**6
    mass = sum(m for _, m in masses)
    check(mass > 0, 'empty deficit lower witness')
    mean = sum(t*m for t, m in masses)/mass
    variance = sum((t-mean)**2*m for t, m in masses)/mass+h*h/12
    # Projected sinc Gram of the function sqrt(lower cell deficit).
    # sin(y)/y >= 1-y²/6, and E[(t-u)²]=2 Var(t).
    raw = ball(mass)*(a/p-a**3*ball(variance)/(3*p)-1/(2*p*ball(left)))
    highest = 2*LOCAL_MODES-1
    # Spherical Bessel Riccati energy gives j_n(x)^2 <= 1/(x²-n(n+1)).
    denominator = (a*ball(left))**2-highest*(highest+1)
    check(denominator > 0, 'oscillatory Bessel projection regime')
    degree_sum = LOCAL_MODES*(2*LOCAL_MODES+1)
    coarse_projection = ball(mass)*2*a*degree_sum/(p*denominator)
    coarse_projected = raw-coarse_projection
    debits, vector_error, head_traces = witness_projection(a, p, left, h, masses, mass)
    projection = max(debits.values())
    projected = raw-projection
    young32 = ball(F(32, 31))*projected
    young223 = ball(F(223, 222))*projected
    # Pushing the normalized frequency witness through the adjoint gives u
    # with Rayleigh quotient at least the frequency quotient (Cauchy–Schwarz).
    # The true block dominates the lower step multiplier. Remove u and bound
    # the remaining positive block by its trace, using the upper step weight.
    trace_upper = ball(upper_mass)*(a/p+1/(2*p*ball(left)))
    deflated = trace_upper-min(head_traces.values())-projected
    check(raw > ball(F(197, 100)) and coarse_projected > ball(F(192, 100))
          and projected > ball(F(39, 20)), 'deficit obstruction does not close')
    check(young32 > 2 and young223 > ball(F(49, 25)), 'pointwise Young obstruction does not close')
    check(deflated < ball(F(3, 20)), 'rank-one localized deflation bound')
    return {'scope': 'lower witness for the positive deficit multiplier; valid in each parity',
            'left_exact': str(left), 'right_exact': str(right), 'cells': len(masses),
            'cell_width_exact': str(h), 'cell_weight_sum_exact': str(mass),
            'raw_norm_lower_dyadic': dyadic(raw.lower()),
            'removed_first_modes_per_parity': LOCAL_MODES,
            'midpoint_projection_vector_error_upper_dyadic': dyadic(vector_error),
            'coarse_projection_norm_debit_upper_dyadic': dyadic(coarse_projection.upper()),
            'coarse_complement_norm_lower_dyadic': dyadic(coarse_projected.lower()),
            'parity_projection_norm_debit_upper_dyadic': {k: dyadic(v) for k, v in debits.items()},
            'parity_complement_norm_lower_dyadic': {k: dyadic((raw-v).lower()) for k, v in debits.items()},
            'projection_norm_debit_upper_dyadic': dyadic(projection.upper()),
            'complement_norm_lower_dyadic': dyadic(projected.lower()),
            'excludes_reusing_localization_cap_exact': '71/40',
            'excludes_proposed_localization_cap_exact': '39/20',
            'pointwise_young_32_deficit_norm_lower_dyadic': dyadic(young32.lower()),
            'pointwise_young_223_deficit_norm_lower_dyadic': dyadic(young223.lower()),
            'local_rank_one_deflation': {
                'scope': 'using the true deficit restricted to the witness band in either parity',
                'deficit_mass_upper_exact': str(upper_mass),
                'trace_upper_dyadic': dyadic(trace_upper.upper()),
                'parity_removed_head_trace_lower_dyadic': {k: dyadic(v) for k, v in head_traces.items()},
                'residual_norm_upper_dyadic': dyadic(deflated.upper()),
            }}


def run():
    a = trial_width()
    with ctx.workprec(BITS):
        terms = prime_terms()
        scalar, gamma, epsilon = scalar_budget(a, terms)
        return {'schema': 'NUMERIA.P93V85.PRIME23_PREFLIGHT.1',
                'width_exact': str(a), 'precision_bits': BITS,
                'regular_prime_powers': [q for q, _ in PRIME_TERMS], 'edge_prime': 23,
                'scalar': scalar, 'quadrature': quadrature(terms),
                'deficit_witness': deficit_witness(a, terms),
                'conditional_schur': schur_budget(endpoint(gamma), endpoint(epsilon), F(49, 25)),
                'full_deficit_table_certified': False, 'localization_cap_certified': False,
                'matrix_built': False, 'crossing_certified': False}


def proposal_counts(stop):
    """Count candidate cells by float64 on a chosen prefix, without certifying it."""
    from math import log, pi, sqrt

    import numpy as np

    if type(stop) is not int or not T < stop <= STOP:
        raise ValueError('expected an integer stop beyond 4500 and at most 21000000')
    terms = [(log(q), 2*log(p)/sqrt(q)) for q, p in PRIME_TERMS]
    curvature = sum(c*w*w for w, c in terms)
    active_count = components = 0
    previous = False
    chunk = 262144
    for start in range(T*16, stop*16, chunk):
        l = np.arange(start, min(start+chunk, stop*16), dtype=np.float64)/16
        midpoint = l+1/32
        trig, slope = np.zeros(l.size), np.zeros(l.size)
        for w, c in terms:
            trig += c*np.cos(w*midpoint)
            slope += c*w*np.sin(w*midpoint)
        arch = np.log(l/(2*pi))-2/l**2-1/(3*l)
        active = 2-arch+trig+np.abs(slope)/32+curvature/2048+1e-5 > 0
        active_count += int(np.count_nonzero(active))
        components += int(active[0] and not previous)
        components += int(np.count_nonzero(active[1:] & ~active[:-1]))
        previous = bool(active[-1])
    return {'scope': 'float64 candidate count, no deficit or gap certified',
            'start': T, 'stop': stop, 'grid_cells': (stop-T)*16,
            'candidate_listed_cells': active_count, 'candidate_components': components}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    output = parser.add_mutually_exclusive_group()
    output.add_argument('--out', type=Path)
    output.add_argument('--verify', type=Path)
    output.add_argument('--scout', type=int, metavar='STOP')
    args = parser.parse_args()
    result = run() if args.scout is None else proposal_counts(args.scout)
    if args.verify:
        check(json.loads(args.verify.read_text(encoding='ascii')) == result, 'preflight replay differs')
        print(f'Verified {args.verify}')
    else:
        encoded = json.dumps(result, indent=2)+'\n'
        if args.out:
            args.out.write_text(encoded, encoding='ascii')
        else:
            print(encoded, end='')


if __name__ == '__main__':
    main()
