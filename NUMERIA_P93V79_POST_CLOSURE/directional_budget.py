"""Exact floor comparisons for the V77 perturbation of the V71 head."""

from fractions import Fraction

from NUMERIA_P93V77.directional import B, BRIDGE, HMAX, K, MU, TAU


def _rational(value):
    if type(value) not in (int, str, Fraction):
        raise ValueError("an exact rational is required")
    return Fraction(value)


def head_budget(alpha):
    """Compare the V77 scalar and worst-case directional budgets for H >= alpha I."""
    alpha = _rational(alpha)
    if alpha <= 0:
        raise ValueError("the externally certified head floor must be positive")

    original_floor = BRIDGE * min(alpha, MU)
    scalar_increment = min(HMAX, original_floor / (2 * K))
    directional_debit = 2 * B + 4 * B * TAU**2
    directional_increment = min(HMAX, alpha / (2 * directional_debit))
    head_floor = alpha - directional_increment * directional_debit
    tail_floor = MU - 4 * directional_increment * B
    if tail_floor < MU / 2:
        raise ArithmeticError("the V77 tail budget does not close")

    return {
        "schema": "NUMERIA.P93V79.DIRECTIONAL_FLOOR_BUDGET.1",
        "scope": "conditional on the supplied certified full-head floor",
        "original_head_floor_lower_exact": str(alpha),
        "original_window_floor_lower_exact": str(original_floor),
        "scalar_v77": {
            "loss_per_ratio_increment_exact": str(K),
            "ratio_increment_exact": str(scalar_increment),
            "adjusted_window_floor_lower_exact": str(original_floor - scalar_increment * K),
        },
        "directional_v77_uniform_budget": {
            "head_debit_per_ratio_increment_exact": str(directional_debit),
            "ratio_increment_exact": str(directional_increment),
            "adjusted_head_floor_lower_exact": str(head_floor),
            "completed_tail_floor_lower_exact": str(tail_floor),
            "adjusted_window_floor_lower_exact": str(BRIDGE * min(head_floor, tail_floor)),
        },
    }


def vector_budget(alpha, h, pvp_upper, schur_debit_upper, *, s=Fraction(1, 16)):
    """Check the refined sufficient inequality on a head direction.

    The two form bounds are per squared norm of the direction. A result
    applies on that head direction with arbitrary tail, or on a subspace
    on which both supplied bounds hold uniformly.
    """
    alpha, h, pvp_upper, schur_debit_upper, s = map(
        _rational, (alpha, h, pvp_upper, schur_debit_upper, s),
    )
    if alpha <= 0 or not 0 <= h <= HMAX or pvp_upper < 28 or schur_debit_upper < 0 or s <= 0:
        raise ValueError("invalid floor, dilation, directional bound or Young parameter")
    tail_reserve = MU - 2 * h * B
    if tail_reserve <= 0:
        raise ArithmeticError("no reserve for the completed tail")

    # E*E <= W/mu. Young on V^(1/2)(P-E)p gives the first bracket.
    # Young on V^(1/2)((P-E)p+z) then leaves mu/2 on z.
    tail_factor = MU / tail_reserve
    debit = tail_factor * ((1 + s) * pvp_upper + (1 + 1 / s) * B * schur_debit_upper / MU)
    head_floor = alpha - h * debit
    return {
        "schema": "NUMERIA.P93V79.DIRECTIONAL_VECTOR_BUDGET.1",
        "scope": "supplied head directions with arbitrary tail",
        "ratio_increment_exact": str(h),
        "head_young_parameter_exact": str(s),
        "tail_young_head_factor_exact": str(tail_factor),
        "pvp_upper_exact": str(pvp_upper),
        "schur_debit_upper_exact": str(schur_debit_upper),
        "head_debit_per_ratio_increment_exact": str(debit),
        "adjusted_head_floor_lower_exact": str(head_floor),
        "completed_tail_floor_lower_exact": str(MU / 2),
        "adjusted_form_floor_lower_exact": str(BRIDGE * min(head_floor, MU / 2)) if head_floor > 0 else None,
        "sufficient_inequality_passed": head_floor > 0,
    }
