"""Directed three-band minorant with the retained physical S43 projections."""

from fractions import Fraction as F

from flint import arb

from NUMERIA_V186S31.certify import N, ball, envelope, lower, upper
from NUMERIA_V186S32.spatial_tail import arch_binet


REFERENCE_FREQUENCY = 1338
FREQUENCIES = (1950, 2600)
CAUGHT_MODES = (512, 1024)
YOUNG_THETA = F(1, 65536)


def concentration(width, parity, frequency, captured):
    """Majorize ||1_[0,s) K (I-P_(N+captured))||^2 by a trace."""
    s = arb(frequency)
    _, _, _, mass, rate = envelope(width, s, parity, cut=N + captured)
    return (mass * -(-rate * s).expm1()).upper()


def band_floors(d, v1, v, g1, g2, theta):
    """Directed floors for the two Young splits of three nested projections."""
    if not (0 < d and 0 < v1 < v and 0 <= g1 < 1 and 0 <= g2 < 1 and 0 < theta < 1):
        raise ArithmeticError("invalid three-band premises")
    second_height = v - v1
    q = 1 + 1/theta
    first_gain = (1 - q*g1)*v1
    second_gain = (1 - q*g2)*second_height
    near = (d - theta*v).lower()
    mid = (d + first_gain - theta*second_height).lower()
    far = (d + first_gain + second_gain).lower()
    if not (0 < near < mid < far):
        raise ArithmeticError("three positive ordered floors required")
    return near, mid, far


def bands(width, p, d):
    """Return Arb lower endpoints and metadata for the S43 row partition."""
    if N != 1050 or p not in (0, 1):
        raise ArithmeticError("fixed cut and one parity required")
    d = arb(d).lower()
    first, second = FREQUENCIES
    g1, g2 = [concentration(width, p, s, captured)
              for s, captured in zip(FREQUENCIES, CAUGHT_MODES, strict=True)]
    v1, v = [(arch_binet(s) - arch_binet(REFERENCE_FREQUENCY)).lower()
             for s in FREQUENCIES]
    near, mid, far = band_floors(d, v1, v, g1, g2, ball(YOUNG_THETA))
    return near, mid, far, {
        "frequencies": [first, second],
        "reference_frequency": REFERENCE_FREQUENCY,
        "Young_theta": str(YOUNG_THETA),
        "middle_start_degree": 2*(N + CAUGHT_MODES[0]) + p,
        "far_start_degree": 2*(N + CAUGHT_MODES[1]) + p,
        "S37_floor": lower(d),
        "near_floor": lower(near),
        "middle_floor": lower(mid),
        "far_floor": lower(far),
        "trace_upper": [upper(g1), upper(g2)],
        "step_heights_lower": [lower(v1), lower(v)],
        "middle_floor_gain_lower": lower(mid - near),
        "inverse_middle_gain_lower": lower(1/near - 1/mid),
    }
