"""Sparse signed Fourier–Legendre correction at the physical head boundary."""

from fractions import Fraction

from flint import arb

from NUMERIA_V186S41.high_arch import expansion
from NUMERIA_V186S43.defect import ball, powered_column


def inverse_power_entries(width, parity, head_modes, order, *, cut=1050):
    """Return exact unnormalized coefficients keyed by (tail degree, head degree).

    The weights are those of the S41 digamma expansion. The positive cut counts
    modes per parity. Multiply each coefficient by its normalization only when
    adding it to an Arb matrix of Fourier–Legendre couplings.
    """
    if type(width) not in (int, str, Fraction):
        raise TypeError("the physical width must be an exact rational")
    width = Fraction(width)
    if type(parity) is not int or parity not in (0, 1):
        raise ValueError("parity must be 0 or 1")
    if type(cut) is not int or type(head_modes) is not int or not 0 <= head_modes <= cut:
        raise ValueError("invalid head or cut")
    if type(order) is not int or not 1 <= order <= 20:
        raise ValueError("inverse-power order must be between 1 and 20")
    first_tail = 2 * cut + parity
    if width <= 0 or 2 * order > first_tail:
        raise ValueError("positive width and clamped primitives are required")
    if head_modes == 0:
        return {}

    coefficients, _ = expansion(order)
    weights = [coefficient * width ** (2 * j) for j, coefficient in enumerate(coefficients, 1)]
    last_head = 2 * (head_modes - 1) + parity
    entries = {}
    for tail_degree in range(first_tail, last_head + 2 * order + 1, 2):
        distance = (tail_degree - last_head) // 2
        for j in range(distance, order + 1):
            # Work at unit width so the recurrence carries only degree denominators.
            column = powered_column(Fraction(1), tail_degree, j, first_tail, False)
            weight = weights[j - 1]
            for head_degree, value in column.items():
                if head_degree <= last_head and value:
                    key = tail_degree, head_degree
                    entries[key] = entries.get(key, Fraction(0)) + weight * value
    return {key: value for key, value in sorted(entries.items()) if value}


def normalized_entry(tail_degree, head_degree, coefficient):
    """Enclose the coefficient of the orthonormal mixed Fourier pair."""
    ratio = arb(2 * tail_degree + 1) / (2 * head_degree + 1)
    return ball(coefficient) * ratio.sqrt()
