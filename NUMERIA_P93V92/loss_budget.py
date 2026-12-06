"""Source-by-source ledger for the existing V91 scalar lower-form debit.

This is accounting only: it does not replace the isotropic debit by a directional
Loewner majorant. The caller retains the exact legacy expression used in V91.
"""
from __future__ import annotations
from flint import arb
from NUMERIA_P93V40.transfer import dyadic


def scalar_loss_ledger(modes: int, rank: int, ordinary_gl: arb, low_gl: arb,
                       exceptional_interpolation: arb, epsilon: arb,
                       exterior_schur: arb, pole_tail: arb) -> dict:
    """Return upward dyadic bounds for each summand in the old scalar debit.

    The ordinary/low quadrature terms are multiplied by the full joint dimension,
    as in the V91 formula. `legacy_loss` reproduces the old grouping exactly.
    The component sum is checked to dominate that grouped upper bound.
    """
    if modes < 0 or rank < 0:
        raise ValueError("dimensions must be nonnegative")
    d = modes + rank
    components = {
        "ordinary_GL_times_dimension": (d * ordinary_gl).upper(),
        "low_frequency_GL_times_dimension": (d * low_gl).upper(),
        "exceptional_interpolation": exceptional_interpolation.upper(),
        "epsilon_global_budget": epsilon.upper(),
        "exterior_schur_cap": exterior_schur.upper(),
        "pole_tail": pole_tail.upper(),
    }
    legacy_loss = (d * (ordinary_gl + low_gl) + exceptional_interpolation
                   + epsilon.upper() + exterior_schur + pole_tail).upper()
    component_sum = sum(components.values(), arb(0)).upper()
    if not component_sum >= legacy_loss:
        raise ArithmeticError("sum of component upper bounds failed to dominate legacy scalar debit")
    return {
        "joint_dimension": d,
        "components_upper_dyadic": {name: dyadic(value) for name, value in components.items()},
        "component_sum_upper_dyadic": dyadic(component_sum),
        "legacy_loss_upper_dyadic": dyadic(legacy_loss),
        "component_sum_dominates_legacy_loss": True,
        "directional_Loewner_certificate": False,
    }
