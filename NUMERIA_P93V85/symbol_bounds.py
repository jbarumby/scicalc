"""Directed bounds for the signed real symbol in the seven Schur bands."""

from fractions import Fraction

from flint import arb, ctx

from NUMERIA_P93V81.coupling import EDGES
from NUMERIA_P93V81.quadrature import ElevenTermSymbol, ball
from NUMERIA_P93V81.source import require


CELLS_PER_UNIT = 32
CAPS = tuple(Fraction(value) for value in ("39/2", "23/2", "47/4", "25/2", "49/4", "47/4", "12"))


def verify_symbol_caps():
    """Evaluate the complete sum on an interval cover, preserving term signs."""
    with ctx.workprec(128):
        symbol = ElevenTermSymbol()
        for left, right, cap in zip(EDGES[:-1], EDGES[1:], CAPS, strict=True):
            cap_ball = ball(cap)
            for cell in range(CELLS_PER_UNIT * left, CELLS_PER_UNIT * right):
                frequency = arb((2 * cell + 1, -6), (1, -6))
                value = symbol(frequency)
                require(value.is_finite() and abs(value) < cap_ball,
                        f"signed symbol cap failed in cell {cell}/{CELLS_PER_UNIT}")
    return CAPS
