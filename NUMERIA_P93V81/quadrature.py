"""Directed analytic GL120 remainder for the eleven regular prime powers."""

from fractions import Fraction as F

from flint import acb, arb, ctx

from NUMERIA_P93V40.transfer import dyadic


PRIME_TERMS = (
    (2, 2), (3, 3), (4, 2), (5, 5), (7, 7), (8, 2),
    (9, 3), (11, 11), (13, 13), (16, 2), (17, 17),
)
T = 4500
ORDER = 120
RHO = 4
A_CAP = F(1473, 1000)
NEAR_ENVELOPE = 100
FAR_ENVELOPE = 10**39
PANELS = tuple((F(k, 4), F(k + 1, 4)) for k in range(64)) + tuple(
    (F(left), F(min(left + 16, T))) for left in range(16, T, 16)
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(number):
    number = F(number)
    return arb(number.numerator) / number.denominator


class ElevenTermSymbol:
    """The shifted symbol s11 = Psi11 - 2 on real or complex frequencies."""

    def __init__(self):
        self.log_pi = arb.pi().log()
        self.frequencies = tuple((arb(q).log(), 2 * arb(p).log() / arb(q).sqrt())
                                 for q, p in PRIME_TERMS)
        self.mass = sum((amplitude for _, amplitude in self.frequencies), arb(0))

    def __call__(self, t):
        quarter = arb(1) / 4
        if isinstance(t, acb):
            rotation = acb(0, 1) * t / 2
            arch = ((quarter + rotation).digamma() + (quarter - rotation).digamma()) / 2
        else:
            t = ball(t) if isinstance(t, F) else arb(t)
            arch = acb(quarter, t / 2).digamma().real
        shift = sum((amplitude * (frequency * t).cos()
                     for frequency, amplitude in self.frequencies), arb(0))
        return arch - self.log_pi - 2 - shift


def _envelope(left):
    return NEAR_ENVELOPE if left < 16 else FAR_ENVELOPE


def panel_entry_remainder(left, right):
    """Exact upward bound for the GL120 error of any entry on this panel.

    An ellipse envelope M gives Chebyshev coefficients bounded by 2 M rho^-k.
    GL120 is exact through degree 239. Both the integral and the positive
    quadrature rule have total mass right-left, so their combined error is at
    most twice that mass times the uniform Chebyshev tail.
    """
    left, right = F(left), F(right)
    if (left, right) not in PANELS:
        raise ValueError("expected a scheduled GL120 panel")
    return F(16 * _envelope(left), 3 * RHO**(2 * ORDER)) * (right - left)


def entry_remainder():
    """Exact entry-error upper bound after summing all scheduled panels."""
    return sum((F(16 * _envelope(left), 3 * RHO**(2 * ORDER)) * (right - left)
                for left, right in PANELS), F(0))


def _panel_certificate(left, right, prime_mass, max_frequency):
    # E_rho extends the real interval at each end by (rho + 1/rho - 2)*h/4.
    # Its imaginary semiaxis is (rho - 1/rho)*h/4.
    h = right - left
    rim = (RHO + F(1, RHO) - 2) * h / 4
    height = (RHO - F(1, RHO)) * h / 4
    shift = 0 if left < 16 else 8
    real_floor = F(1, 4) + shift - height / 2
    modulus_cap = F(1, 4) + shift + (right + rim + height) / 2
    require(real_floor > 0, "the shifted digamma arguments may meet a pole")
    if shift:
        # For w = 1/4 ± iz/2, |w + j| >= |Re(z)|/2 along the recurrence.
        real_z_min = left - rim
        require(real_z_min > 0, "the far-panel digamma recurrence meets a pole")
        recurrence = F(2 * shift, 1) / real_z_min
    else:
        recurrence = F(0)

    pi = arb.pi()
    re = ball(real_floor)
    y = ball(height)
    # Binet: |psi(w)-log(w)+1/(2w)| <= 1/(12*Re(w)^2).
    log_cap = max(ball(modulus_cap).log().upper(), (-re.log()).upper()) + pi / 2
    digamma_cap = log_cap + 1 / (2 * re) + 1 / (12 * re**2) + ball(recurrence)
    symbol_cap = digamma_cap + pi.log() + 2 + prime_mass * (max_frequency * y).cosh()
    # The analytic integrand uses F_n(z) F_m(-z) s11(z) / pi on [0,T].
    # Cauchy–Schwarz gives |F_n(z)| <= sqrt(2a) exp(a|Im z|).
    integrand_cap = 2 * ball(A_CAP) * (2 * ball(A_CAP) * y).exp() * symbol_cap / pi
    require(integrand_cap < _envelope(left), f"GL120 envelope failed on [{left}, {right}]")
    return digamma_cap.upper(), integrand_cap.upper()


def quadrature_budget(width, modes=3450):
    """Replay analyticity and all 345 directed panel envelopes at the new width."""
    if type(width) not in (str, int, F) or type(modes) is not int or modes < 1:
        raise ValueError("expected an exact rational width and positive integral modes")
    a = F(width)
    require(0 < a < A_CAP, "width exceeds the supported analytic cap")
    require(len(PANELS) == 345 and PANELS[0][0] == 0 and PANELS[-1][1] == T
            and all(0 < right - left <= (F(1, 4) if left < 16 else 16)
                    for left, right in PANELS)
            and all(current[1] == following[0] for current, following in zip(PANELS, PANELS[1:])),
            "quadrature panels do not partition the full frequency interval")
    entry = entry_remainder()
    with ctx.workprec(256):
        symbol = ElevenTermSymbol()
        require(symbol.mass < 12 and symbol.frequencies[-1][0] < 3, "regular prime mass or frequency")
        checked = [_panel_certificate(left, right, symbol.mass, symbol.frequencies[-1][0])
                   for left, right in PANELS]
        summary = []
        for name, bound, rows in (("near", NEAR_ENVELOPE, checked[:64]),
                                  ("far", FAR_ENVELOPE, checked[64:])):
            summary.append({
                "family": name,
                "panel_count": len(rows),
                "digamma_modulus_upper_dyadic": dyadic(max(row[0] for row in rows)),
                "integrand_modulus_upper_dyadic": dyadic(max(row[1] for row in rows)),
                "adopted_integrand_envelope": str(bound),
            })
    return {
        "schema": "NUMERIA.P93V81.GL120_ANALYTIC.1",
        "width_exact": str(a),
        "width_cap_exact": str(A_CAP),
        "quadrature_order": ORDER,
        "polynomial_degree_exact": 2 * ORDER - 1,
        "bernstein_rho": RHO,
        "regular_prime_powers": [q for q, _ in PRIME_TERMS],
        "panel_count": len(PANELS),
        "panel_families": summary,
        "entry_error_upper_exact": str(entry),
        "modes_per_parity": modes,
        "operator_norm_error_upper_exact": str(modes * entry),
        "scope": "analytic quadrature remainder; arithmetic at the nodes requires Arb enclosures",
    }
