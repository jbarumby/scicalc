"""Exact outer Schur budget for the V81 prime-19 minorant."""

from fractions import Fraction
from math import factorial, isqrt

from NUMERIA_P93V46_BANDS.bands import expup, up
from NUMERIA_P93V79_POST_CLOSURE.next_nineteen import feasibility


CUT = 3450
T = 4500
OMEGA = 50_000_000
SYMBOL_CAP = 20
A_LO = Fraction(1472, 1000)
A_HI = Fraction(1473, 1000)
PI_LO = Fraction(157, 50)
EDGES = (0, 500, 1000, 2000, 3000, 4000, 4250, T)
RHOS = tuple(map(Fraction, ("18", "9", "9/2", "11/4", "7/4", "8/5", "4/3")))
SMALL_WEIGHT = Fraction(1, 1024)
FREQUENCY_WEIGHTS = (SMALL_WEIGHT,)*6 + (1 - 8*SMALL_WEIGHT,)
EDGE_NORM_SQUARED = 16_000_000


def _decode_dyadic(pair):
    mantissa, exponent = pair
    return int(mantissa) * Fraction(2)**exponent


def _concentration(left, right, rho):
    """Bound the trace of the normalized Fourier map from either tail parity."""
    d = rho - 1/rho
    # Degree 2*CUT-1 Chebyshev truncation of exp(i*a*t*x/a) on [-a,a]
    # leaves a pointwise remainder bounded by
    # 2*rho**(-2*CUT)*exp(a*abs(t)*d/2)/(1-1/rho).
    # Square, integrate over x, then integrate dt/pi over the positive band.
    envelope = expup(A_HI * right * d)
    effective_length = min(Fraction(right-left), 1/(A_LO*d))
    estimate = 8*A_HI*effective_length * envelope * rho**(-4*CUT) / (PI_LO*(1-1/rho)**2)
    # Cap decimal growth of irrelevant tiny positive early-band bounds.
    return up(max(estimate, Fraction(1, 2**3072)))


def _upper_sqrt(value):
    scale = 2**80
    z = value * scale**2
    rounded = -(-z.numerator // z.denominator)
    root = isqrt(rounded)
    return Fraction(root + (root**2 < rounded), scale)


def coupling(localization_cap, *, preflight=None):
    """Build a Schur budget conditional on a verified V80 localization cap.

    An optional preflight must be the directed result of V79 feasibility().
    The finite head has to prove A minus the returned Schur debits, where A
    is the leading block of the minorant already charged for the edge.
    """
    c = Fraction(localization_cap)
    if not 0 < c < 2:
        raise ValueError("a strictly positive localization reserve is required")
    edge = feasibility() if preflight is None else preflight
    width = Fraction(edge["trial_half_width_exact"])
    gamma = _decode_dyadic(edge["edge_gamma_upper_dyadic"])
    epsilon = _decode_dyadic(edge["edge_epsilon_upper_dyadic"])
    if (not A_LO < width < A_HI or edge["edge_cutoff"] != OMEGA
            or edge["low_frequency_cutoff"] != T or edge["test_cut_per_parity"] != CUT
            or edge["low_symbol_absolute_bound"] != SYMBOL_CAP
            or min(gamma, epsilon, _decode_dyadic(edge["edge_binet_slack_lower_dyadic"])) <= 0
            or Fraction(OMEGA, 1)/PI_LO >= EDGE_NORM_SQUARED):
        raise ArithmeticError("V81 width, multiplier or edge premises differ")

    if not expup(Fraction(3, 2)) < 5:
        raise ArithmeticError("the exponential bound for the pole did not close")
    fact = factorial(2*CUT)
    pole_tail = Fraction(30, fact**2)
    extra_tail = up(pole_tail + gamma*EDGE_NORM_SQUARED + epsilon)
    full_concentration = _concentration(0, T, RHOS[-1])
    mu = 2 - c - SYMBOL_CAP*full_concentration - extra_tail
    if mu <= 0:
        raise ArithmeticError("the exterior tail has no positive certified floor")

    if sum(FREQUENCY_WEIGHTS) + 2*SMALL_WEIGHT != 1 or min(FREQUENCY_WEIGHTS) <= 0:
        raise ArithmeticError("the cross-band Young weights must sum to one")
    bands = []
    coefficients = []
    for left, right, rho, weight in zip(EDGES[:-1], EDGES[1:], RHOS, FREQUENCY_WEIGHTS, strict=True):
        g = _concentration(left, right, rho)
        coefficient = SYMBOL_CAP**2*g/(weight*mu)
        coefficients.append(coefficient)
        bands.append({"left": left, "right": right, "bernstein_rho_exact": str(rho),
                      "concentration_upper_exact": str(g), "young_weight_exact": str(weight),
                      "schur_gram_coefficient_upper_exact": str(coefficient)})

    # ||Q v||^2 < 15/(2N)!^2 by Taylor, and ||v||^2 < e^(3/2) < 5.
    # The cross norm of the pole 2 vv* is consequently below 48/(2N)!.
    denominator_scale = SMALL_WEIGHT*mu
    pole_cross = Fraction(48**2, fact**2)/denominator_scale
    edge_cross = gamma**2*EDGE_NORM_SQUARED/denominator_scale
    cross_norm_over_mu = up(max(coefficients) + pole_cross + edge_cross*EDGE_NORM_SQUARED)
    elimination = _upper_sqrt(cross_norm_over_mu/mu)
    return {
        "schema": "NUMERIA.P93V81.COUPLING.1",
        "scope": "conditional on the verified V80 spectral and localization premises and the exact V81 width",
        "width_exact": str(width), "cut_per_parity": CUT, "low_frequency_cutoff": T,
        "edge_cutoff": OMEGA, "symbol_absolute_cap": SYMBOL_CAP, "localization_cap_exact": str(c),
        "full_low_band_concentration_upper_exact": str(full_concentration),
        "tail_extra_loss_upper_exact": str(extra_tail), "tail_floor_lower_exact": str(mu),
        "bands": bands,
        "pole_schur_debit": {"numerator": 48**2, "factorial_argument": 2*CUT,
                             "factorial_power": 2, "denominator_scale_exact": str(denominator_scale)},
        "edge_gamma_upper_exact": str(gamma), "edge_epsilon_upper_exact": str(epsilon),
        "edge_norm_squared_upper": EDGE_NORM_SQUARED,
        "edge_cross_coefficient_upper_exact": str(edge_cross),
        "edge_total_coefficient_upper_exact": str(gamma + edge_cross),
        "cross_norm_squared_over_mu_upper_exact": str(cross_norm_over_mu),
        "elimination_norm_upper_exact": str(elimination),
        "bridge_factor_lower_exact": str(1/(1 + elimination)**2),
        "crossing_certified": False,
    }
