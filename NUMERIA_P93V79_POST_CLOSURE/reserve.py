"""Exact width transfer using the reserves of an authenticated V71 plan."""

from fractions import Fraction as F
import re

from NUMERIA_P93V46_BANDS.bands import expup
from NUMERIA_P93V76.stability import A_HI, A_LO, log
from NUMERIA_P93V77.directional import HMAX, OMEGA, S, constants as directional_constants


T = 4500
STOP = 1_500_000
LOSS = S * T + 28
TABLE_SHA256 = "58d1e0010ffd264b7d99b28b432a5221fb82156483f801f90acb933eef7c0561"
_HASH = re.compile(r"[0-9a-f]{64}")


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def _exact(value):
    if type(value) not in (int, str, F):
        raise ValueError("expected an exact rational width or form floor")
    return F(value)


def _positive_dyadic(pair, name):
    require(isinstance(pair, list) and len(pair) == 2
            and isinstance(pair[0], str) and re.fullmatch(r"[1-9][0-9]*", pair[0])
            and type(pair[1]) is int, f"invalid positive dyadic for {name}")
    return F(int(pair[0])) * F(2)**pair[1]


def _spectral_reserves(data, width):
    require(data.get("schema") == "NUMERIA.P93V71.PLAN.1"
            and _exact(data["width_exact"]) == width and data.get("T") == T
            and data.get("omega") == OMEGA and data.get("table_sha256") == TABLE_SHA256,
            "width, cutoffs or deficit table do not match the V71 plan")
    certificate = data.get("spectral_certificate")
    require(isinstance(certificate, dict)
            and certificate.get("schema") == "NUMERIA.P93V58.SPECTRAL_REPLAY.1"
            and certificate.get("status") == "certified"
            and certificate.get("table_sha256") == TABLE_SHA256
            and certificate.get("start") == 1600 and certificate.get("stop") == STOP
            and 1600 < T < STOP < OMEGA
            and type(certificate.get("accepted_listed")) is int and certificate["accepted_listed"] > 0
            and type(certificate.get("accepted_omitted")) is int and certificate["accepted_omitted"] > 0
            and isinstance(certificate.get("ordered_leaf_sha256"), str)
            and _HASH.fullmatch(certificate["ordered_leaf_sha256"]),
            "the authenticated replay must cover the listed cells and their gaps")
    listed = _positive_dyadic(certificate.get("minimum_listed_lower_dyadic"), "listed margin")
    omitted = _positive_dyadic(certificate.get("minimum_omitted_lower_dyadic"), "omitted margin")
    analytic = _positive_dyadic(certificate.get("tail_margin_lower_dyadic"), "Binet margin")
    return listed, omitted, analytic


def reserve(data, width_a, full_floor):
    """Transfer the supplied positive whole-form floor on the fixed prime set."""
    a, m = _exact(width_a), _exact(full_floor)
    require(A_LO < a < A_HI and log(17)[1] < 2 * a and m > 0,
            "expected the prime-17 width and a strictly positive full-form floor")
    listed, omitted, analytic = _spectral_reserves(data, a)
    # V77 supplies signed archimedean/pole bounds and absorbs the prime
    # perturbation above Omega for every h <= HMAX.
    directional_constants()
    hmax = min(HMAX, min(listed, omitted) / (S * STOP), analytic / (S * OMEGA))
    h = min(hmax, m / (2 * LOSS))
    b = a * (1 + h)
    require(h > 0 and log(17)[1] < 2 * b < log(19)[0] and m - LOSS * h >= m / 2,
            "the fixed prime set or positive form floor would be lost")
    return {
        "schema": "NUMERIA.P93V79.RETAINED_SPECTRAL_RESERVE.1",
        "scope": "finite local width extension with authenticated V71 plan and full-form floor",
        "width_exact": str(a),
        "initial_full_form_floor_lower_exact": str(m),
        "directional_cutoff": T,
        "spectral_table_stop": STOP,
        "edge_frequency_cutoff": OMEGA,
        "deficit_table_sha256": TABLE_SHA256,
        "listed_margin_lower_exact": str(listed),
        "omitted_margin_lower_exact": str(omitted),
        "binet_tail_margin_lower_exact": str(analytic),
        "ratio_increment_cap_exact": str(hmax),
        "loss_per_ratio_increment": LOSS,
        "ratio_increment_exact": str(h),
        "width_increment_exact": str(b - a),
        "target_half_width_exact": str(b),
        "new_floor_lower_exact": str(m - LOSS * h),
        "prime19_crossing_certified": False,
        "global_riemann_hypothesis_certified": False,
    }


def directional_gl120_bounds():
    """Independent Bernstein constants for the signed prime slope on [0,4500]."""
    directional_constants()
    # Lower bound for pi from Machin's formula and two alternating sums.
    def atan_sum(q, n):
        return sum((F((-1)**j, (2*j + 1)*q**(2*j + 1)) for j in range(n)), F(0))

    pi_lower = F(157, 50)
    require(16 * atan_sum(5, 8) - 4 * atan_sum(239, 9) > pi_lower, "pi lower bound")
    # Positive-frequency normalization is 1/pi. For a panel with
    # imaginary semiaxis y, the Fourier pair is bounded by 2a exp(2ay).
    # The slope's modulus is at most |z| S exp(y log(17)).
    log_prime_upper = log(17)[1]
    near, far = F(15, 64), F(15)
    panel_data = ((17, near, 10**4, 10**3), (T + 24, far, 10**42, 10**27))
    for modulus, y, envelope, quadratic in panel_data:
        bound = 2 * A_HI * modulus * S / pi_lower * expup(y * (2 * A_HI + log_prime_upper))
        require(bound < envelope, "directional slope exceeds the proposed ellipse envelope")
        require(2 * A_HI * modulus**2 / pi_lower * expup(2*A_HI*y) < quadratic,
                "quadratic remainder exceeds the proposed ellipse envelope")
    error = F(16, 3 * 4**240) * (16 * 10**4 + (T - 16) * 10**42)
    quadratic_error = F(16, 3 * 4**240) * (16 * 10**3 + (T - 16) * 10**27)
    return {
        "schema": "NUMERIA.P93V79.DIRECTIONAL_GL120_BOUNDS.1",
        "scope": "entry error for the analytic chord slope only; constant part uses band Gram",
        "quadrature_order": 120,
        "rho": 4,
        "near_envelope": 10**4,
        "far_envelope": str(10**42),
        "entry_error_upper_exact": str(error),
        "quadratic_near_envelope": 10**3,
        "quadratic_far_envelope": str(10**27),
        "quadratic_entry_error_upper_exact": str(quadratic_error),
    }
