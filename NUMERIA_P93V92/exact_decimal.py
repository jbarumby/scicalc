"""Exact decimal-text I/O for arbitrarily large integers and Fractions.

Python 3.11+ limits int<->decimal conversion length by default. These routines
preserve the historical ``numerator/denominator`` JSON string schema without
changing that process-wide security setting or passing through floating point.
"""
from __future__ import annotations

import re
from fractions import Fraction

_BASE = 1_000_000_000
_DECIMAL = re.compile(r"[+-]?[0-9]+\Z")


def int_to_decimal(value: int) -> str:
    """Return exact base-10 text using only conversions of <=9-digit limbs."""
    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError("expected an integer, not bool or an approximate value")
    if value == 0:
        return "0"
    sign = "-" if value < 0 else ""
    value = abs(value)
    limbs = []
    while value:
        value, limb = divmod(value, _BASE)
        limbs.append(limb)
    return sign + str(limbs[-1]) + "".join(f"{limb:09d}" for limb in reversed(limbs[:-1]))


def decimal_to_int(text: str) -> int:
    """Parse exact base-10 integer text without one giant ``int(text)`` call."""
    if not isinstance(text, str) or not _DECIMAL.fullmatch(text):
        raise ValueError("invalid decimal integer text")
    sign = -1 if text.startswith("-") else 1
    digits = text[1:] if text[:1] in "+-" else text
    value = 0
    first = len(digits) % 9 or 9
    value = int(digits[:first])
    for start in range(first, len(digits), 9):
        value = value * _BASE + int(digits[start:start + 9])
    return sign * value


def fraction_to_text(value: Fraction) -> str:
    """Serialize an exact rational in the legacy ``numerator/denominator`` form."""
    if not isinstance(value, Fraction):
        if isinstance(value, bool) or not isinstance(value, int):
            raise TypeError("expected Fraction or exact integer")
        value = Fraction(value)
    numerator = int_to_decimal(value.numerator)
    if value.denominator == 1:
        return numerator
    return f"{numerator}/{int_to_decimal(value.denominator)}"


def fraction_from_text(text: str) -> Fraction:
    """Parse an integer or ``numerator/denominator`` without Python's digit cap."""
    if not isinstance(text, str):
        raise TypeError("expected rational text")
    if text.count("/") > 1:
        raise ValueError("invalid rational text")
    if "/" in text:
        numerator, denominator = text.split("/", 1)
        return Fraction(decimal_to_int(numerator), decimal_to_int(denominator))
    return Fraction(decimal_to_int(text))
