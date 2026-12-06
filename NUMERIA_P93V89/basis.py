"""Bind all reduced blocks to the same interval Cholesky coordinates."""

from fractions import Fraction as F

from flint import arb, arb_mat

from NUMERIA_P93V87.enriched import _cholesky
from NUMERIA_P93V88.gram import identity

from .provenance import enclosure, read_gram


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def decode(pair):
    mantissa, exponent = pair
    require(type(exponent) is int, "integer dyadic exponent")
    return int(mantissa)*F(2)**exponent


def ball(value):
    value = F(value)
    return arb(value.numerator)/value.denominator


def projection(parity, modes=600):
    """Return the archived Gram and directed Cholesky for an exact projection."""
    sectors = read_gram()["parities"]
    record = next(item for item in sectors if item["parity"] == parity)
    row = next(item for item in record["projected"] if item["removed_legendre_modes"] == modes)
    gram = arb_mat([[enclosure(pair) for pair in values] for values in row["gram_intervals"]])
    require(gram.nrows() == gram.ncols() == 12, "refined moment dimension")
    lower, pivots = _cholesky(gram)
    require(all(p > 0 for p in pivots), "directed Cholesky for archived projection")
    return gram, lower


def orthonormalize(gram_term, lower):
    """Transport a bilinear form A to L^{-1} A L^{-T}."""
    n = lower.nrows()
    require(gram_term.nrows() == gram_term.ncols() == lower.ncols() == n,
            "bilinear form and Cholesky dimensions differ")
    result = lower.solve(lower.solve(gram_term).transpose()).transpose()
    for i in range(n):
        for j in range(i):
            value = result[i, j].intersection(result[j, i])
            require(value.is_finite(), "mixed transport produced a non-finite enclosure")
            result[i, j] = result[j, i] = value
        require(result[i, i].is_finite(), "diagonal transport produced a non-finite enclosure")
    return result


def embedding(lower_local, lower_final, legendre):
    """Coordinates of U_local in the orthogonal basis P_N plus U_final."""
    rank = lower_local.nrows()
    require(lower_local.ncols() == lower_final.nrows() == lower_final.ncols() == rank
            and legendre.ncols() == rank, "localization embedding dimensions")
    inverse = lower_local.solve(identity(rank)).transpose()
    return legendre*inverse, lower_final.transpose()*inverse
