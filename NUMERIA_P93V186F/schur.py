"""Directed Schur, residual and congruence tests in the physical metric."""

from dataclasses import dataclass
from fractions import Fraction

from flint import arb, arb_mat, fmpq, fmpq_mat


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def rational(value):
    """No binary64 is accepted for a physical shift, debit or witness."""
    if isinstance(value, fmpq):
        return value
    if isinstance(value, (int, Fraction, str)) and not isinstance(value, bool):
        value = Fraction(value)
        return fmpq(value.numerator, value.denominator)
    raise TypeError("expected an exact rational")


def identity(size):
    result = arb_mat(size, size)
    for i in range(size):
        result[i, i] = 1
    return result


def symmetric(matrix):
    n = matrix.nrows()
    require(n > 0 and matrix.ncols() == n, "nonempty square matrix required")
    result = arb_mat(n, n)
    for i in range(n):
        for j in range(i + 1):
            value = matrix[i, j] if i == j else matrix[i, j].intersection(matrix[j, i])
            require(value.is_finite(), "nonfinite symmetric matrix enclosure")
            result[i, j] = result[j, i] = value
    return result


@dataclass(frozen=True)
class Gate:
    certified: bool
    method: str
    first_unresolved_index: int | None = None
    decisive_lower: arb | fmpq | None = None


def interval_ldl(matrix):
    """Directed elimination. A nonpositive lower endpoint is inconclusive."""
    matrix = symmetric(matrix)
    n = matrix.nrows()
    lower = arb_mat(n, n)
    pivots = []
    for i in range(n):
        pivot = matrix[i, i] - sum((lower[i, k] ** 2 * pivots[k] for k in range(i)), arb(0))
        if not pivot.is_finite() or not pivot > 0:
            return Gate(False, "interval_ldl", i, pivot.lower())
        pivots.append(pivot)
        for j in range(i + 1, n):
            correction = sum((lower[j, k] * lower[i, k] * pivots[k] for k in range(i)), arb(0))
            lower[j, i] = (matrix[j, i] - correction) / pivot
    return Gate(True, "interval_ldl", decisive_lower=min(p.lower() for p in pivots))


def exact_ldl(matrix):
    """Independent rational symmetric elimination for a point matrix."""
    require(isinstance(matrix, fmpq_mat) and matrix.nrows() == matrix.ncols() and matrix.nrows() > 0,
            "nonempty exact rational square matrix required")
    require(matrix == matrix.transpose(), "exact rational matrix must be symmetric")
    work = fmpq_mat(matrix)
    pivots = []
    for k in range(work.nrows()):
        pivot = work[k, k]
        if pivot <= 0:
            return Gate(False, "exact_ldl", k, pivot)
        pivots.append(pivot)
        for i in range(k + 1, work.nrows()):
            for j in range(k + 1, i + 1):
                updated = work[i, j] - work[i, k] * work[j, k] / pivot
                work[i, j] = work[j, i] = updated
    return Gate(True, "exact_ldl", decisive_lower=min(pivots))


def positivity(matrix, *, witness=None, allow_ldl=True):
    """Certify by directed Gershgorin or LDL, optionally after congruence."""
    matrix = symmetric(matrix)
    if witness is not None:
        require(isinstance(witness, fmpq_mat) and witness.nrows() == witness.ncols() == matrix.nrows(),
                "square exact rational congruence witness required")
        factor = arb_mat(witness)
        # Positivity of the square congruence also proves witness invertibility.
        matrix = symmetric(factor.transpose() * (matrix * factor))
    n = matrix.nrows()
    bounds = [(matrix[i, i] - sum((abs(matrix[i, j]).upper() for j in range(n) if j != i), arb(0))).lower()
              for i in range(n)]
    index = min(range(n), key=bounds.__getitem__)
    if bounds[index] > 0:
        return Gate(True, "gershgorin", decisive_lower=bounds[index])
    if allow_ldl:
        return interval_ldl(matrix)
    return Gate(False, "gershgorin", index, bounds[index])


def _nonsingular(factor):
    n = factor.nrows()
    diagonal = all(factor[i, i] != 0 for i in range(n))
    upper = all(factor[i, j] == 0 for i in range(n) for j in range(i))
    lower = all(factor[j, i] == 0 for i in range(n) for j in range(i))
    if upper or lower:
        return diagonal
    return factor.det() != 0


@dataclass(frozen=True)
class Shifted:
    head: arb_mat
    cross: arb_mat
    tail: arb_mat


def physical_shift(head, cross, tail, factor, gram, h, *, head_debit=0, tail_debit=0):
    """Inputs head and cross already use R. Gram is the new physical metric."""
    n, m = cross.nrows(), cross.ncols()
    require(head.nrows() == head.ncols() == n and tail.nrows() == tail.ncols() == m
            and gram.nrows() == gram.ncols() == m and n > 0 and m > 0, "block dimensions")
    require(isinstance(factor, fmpq_mat) and factor.nrows() == factor.ncols() == n
            and _nonsingular(factor), "exact invertible preconditioner required")
    require(all(x.is_finite() for x in cross.entries()), "finite cross block required")
    require(positivity(gram).certified, "new physical metric is unresolved")
    h, head_debit, tail_debit = map(rational, (h, head_debit, tail_debit))
    require(h >= 0 and head_debit >= 0 and tail_debit >= 0, "nonnegative physical shift and debits")
    r = arb_mat(factor)
    leading = symmetric(head - arb(h) * (r.transpose() * r) - arb(head_debit) * identity(n))
    trailing = symmetric(tail - arb(h) * gram - arb(tail_debit) * identity(m))
    return Shifted(leading, cross, trailing)


def join(blocks):
    n, m = blocks.cross.nrows(), blocks.cross.ncols()
    top = [[blocks.head[i, j] for j in range(n)] + [blocks.cross[i, j] for j in range(m)]
           for i in range(n)]
    bottom = [[blocks.cross[j, i] for j in range(n)] + [blocks.tail[i, j] for j in range(m)]
              for i in range(m)]
    return arb_mat(top + bottom)


def dyadic_proposal(matrix, fractional_bits):
    """Freeze a midpoint scout to exact dyadics; verify it separately."""
    require(type(fractional_bits) is int and fractional_bits >= 0, "nonnegative dyadic precision")
    scale = 1 << fractional_bits
    rows = []
    for i in range(matrix.nrows()):
        row = []
        for j in range(matrix.ncols()):
            mantissa, exponent = matrix[i, j].mid().man_exp()
            lattice = Fraction(int(mantissa)) * Fraction(2) ** (int(exponent) + fractional_bits)
            row.append(fmpq(round(lattice), scale))
        rows.append(row)
    return fmpq_mat(rows)


def residual_schur(blocks, solution, leading_floor, *, head_witness=None):
    """Prove the proposed positive bound A >= bI and enclose a sufficient Schur."""
    a, c, d = blocks.head, blocks.cross, blocks.tail
    b = rational(leading_floor)
    require(b > 0 and isinstance(solution, fmpq_mat)
            and solution.nrows() == c.nrows() and solution.ncols() == c.ncols(),
            "positive leading floor and exact rectangular residual witness required")
    gate = positivity(a - arb(b) * identity(a.nrows()), witness=head_witness)
    if not gate.certified:
        return None, gate
    x = arb_mat(solution)
    ax = a * x
    z = c - ax
    center = x.transpose() * c
    schur = symmetric(d - center - center.transpose() + x.transpose() * ax - (z.transpose() * z) / arb(b))
    return schur, gate


def scalar_schur(gram_cross, tail, gram, h, old_floor, gamma, head_debit, tail_debit):
    """Use A_R >= gamma I and R*R <= A_R / old_floor. Inputs are bound separately."""
    h, old_floor, gamma, head_debit, tail_debit = map(rational, (h, old_floor, gamma, head_debit, tail_debit))
    require(0 <= h < old_floor and gamma > 0 and head_debit >= 0 and tail_debit >= 0,
            "valid conditional scalar premises required")
    n = tail.nrows()
    require(tail.ncols() == n and gram.nrows() == gram.ncols() == gram_cross.nrows() == gram_cross.ncols() == n,
            "scalar lower blocks share one geometry")
    b = (1 - h / old_floor) * gamma - head_debit
    if b <= 0:
        return None, b
    block = tail - arb(h) * gram - arb(tail_debit) * identity(n)
    return symmetric(block - gram_cross / arb(b)), b
