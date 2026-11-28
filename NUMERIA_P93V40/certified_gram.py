"""Exact tiled integer products and an Arb norm bound for Gram quantization."""

from dataclasses import dataclass

from flint import arb, arb_mat, fmpz_mat
import numpy as np


_FLOAT64_INTEGER_LIMIT = 1 << 53
_INT64_MAX = (1 << 63) - 1


def _absolute_max(array):
    return max(abs(int(array.min())), abs(int(array.max())))


def _validate_factor(array):
    if not isinstance(array, np.ndarray) or array.dtype != np.int64:
        raise TypeError("expected a signed int64 NumPy array")
    if array.ndim != 2 or min(array.shape) == 0:
        raise ValueError("expected a nonempty matrix")


def exact_float64_tile(left, right):
    """Compute left.T @ right exactly with individually bounded operations.

    A tile with k rows and input magnitudes bounded by a and b has all
    products and every partial sum bounded by k*a*b. Under 2**53 all
    these integers are representable in binary64. Elementwise ufuncs
    perform the stated operations without any assumption about a BLAS
    implementation or matrix-product algorithm.
    """
    _validate_factor(left)
    _validate_factor(right)
    if left.shape[0] != right.shape[0]:
        raise ValueError("the factors must have the same number of rows")
    rows, left_columns = left.shape
    shape = left_columns, right.shape[1]
    magnitude = _absolute_max(left) * _absolute_max(right)
    if not magnitude:
        return np.zeros(shape, dtype=np.int64)
    if rows * magnitude >= _FLOAT64_INTEGER_LIMIT:
        raise OverflowError("the binary64 partial-sum bound does not close")

    left = left.astype(np.float64)
    right = right.astype(np.float64)
    result = np.zeros(shape, dtype=np.float64)
    product = np.empty_like(result)
    for a, b in zip(left, right, strict=True):
        np.multiply(a[:, None], b[None, :], out=product)
        np.add(result, product, out=result)
    return result.astype(np.int64)


def _limbs(values, digit_bits):
    count = max(1, (_absolute_max(values).bit_length() + digit_bits - 1) // digit_bits)
    mask = (1 << digit_bits) - 1
    digits = []
    for _ in range(count - 1):
        digits.append(values & mask)
        values = values >> digit_bits
    digits.append(values)
    return digits


def _digit_dot(left, right, max_tile_rows):
    rows, columns = left.shape
    magnitude = _absolute_max(left) * _absolute_max(right)
    result = np.zeros((columns, right.shape[1]), dtype=np.int64)
    if not magnitude:
        return result
    if rows * magnitude > _INT64_MAX:
        raise OverflowError("the int64 digit accumulation bound does not close")
    tile_rows = min(max_tile_rows, (_FLOAT64_INTEGER_LIMIT - 1) // magnitude)
    for first in range(0, rows, tile_rows):
        last = first + tile_rows
        result += exact_float64_tile(left[first:last], right[first:last])
    return result


def exact_integer_gram(values, *, digit_bits=20, max_tile_rows=256):
    """Compute Q.T @ Q in integers by multiplying and recombining signed limbs."""
    _validate_factor(values)
    if type(digit_bits) is not int or not 1 <= digit_bits <= 26:
        raise ValueError("digit_bits must be an integer in [1, 26]")
    if type(max_tile_rows) is not int or max_tile_rows < 1:
        raise ValueError("max_tile_rows must be a positive integer")
    digits = _limbs(values, digit_bits)
    columns = values.shape[1]
    gram = fmpz_mat(columns, columns)
    for i, left in enumerate(digits):
        for j in range(i + 1):
            tile_sum = _digit_dot(left, digits[j], max_tile_rows)
            contribution = fmpz_mat(columns, columns, [int(x) for x in tile_sum.flat])
            if i != j:
                contribution += contribution.transpose()
            gram += contribution * (1 << (digit_bits * (i + j)))
    return gram


def flint_integer_gram(values, *, max_tile_rows=256):
    """Compute Q.T @ Q with exact FLINT integer products and bounded row storage."""
    _validate_factor(values)
    if type(max_tile_rows) is not int or max_tile_rows < 1:
        raise ValueError("max_tile_rows must be a positive integer")
    columns = values.shape[1]
    gram = fmpz_mat(columns, columns)
    for first in range(0, values.shape[0], max_tile_rows):
        rows = values[first:first + max_tile_rows]
        block = fmpz_mat(rows.shape[0], columns, [int(x) for x in rows.flat])
        gram += block.transpose() * block
    return gram


def _round_scaled(midpoint, fractional_bits):
    mantissa, exponent = (int(x) for x in midpoint.man_exp())
    shift = exponent + fractional_bits
    if shift >= 0:
        return mantissa << shift
    magnitude = abs(mantissa)
    if magnitude.bit_length() < -shift:
        return 0
    denominator = 1 << -shift
    lower, remainder = divmod(magnitude, denominator)
    rounded = lower + (2 * remainder > denominator or
                       (2 * remainder == denominator and lower % 2 == 1))
    return rounded if mantissa >= 0 else -rounded


@dataclass(frozen=True)
class QuantizedFactor:
    integers: np.ndarray
    fractional_bits: int
    approximation_frobenius_squared: arb
    error_frobenius_squared_upper: arb

    def gram_error_upper(self):
        """Bound the Gram error in operator norm for all factors in the input balls."""
        squared_error = self.error_frobenius_squared_upper
        mixed = self.approximation_frobenius_squared * squared_error
        return (2 * mixed.sqrt() + squared_error).upper()


def quantize_factor(factor, fractional_bits):
    """Round Arb midpoints to signed dyadics and enclose the Frobenius error."""
    if not isinstance(factor, arb_mat):
        raise TypeError("expected an Arb matrix")
    if min(factor.nrows(), factor.ncols()) < 1:
        raise ValueError("expected a nonempty factor")
    if type(fractional_bits) is not int:
        raise ValueError("fractional_bits must be an exact integer")
    integers = np.empty((factor.nrows(), factor.ncols()), dtype=np.int64)
    norm_sum = 0
    error = arb(0)
    for i in range(factor.nrows()):
        for j in range(factor.ncols()):
            value = factor[i, j]
            if not value.is_finite():
                raise ValueError("factor entries must be finite")
            rounded = _round_scaled(value.mid(), fractional_bits)
            if not -_INT64_MAX - 1 <= rounded <= _INT64_MAX:
                raise OverflowError("a rounded factor entry exceeds int64")
            integers[i, j] = rounded
            norm_sum += rounded * rounded
            directed = abs(value - arb((rounded, -fractional_bits))).upper()
            error += directed * directed
    integers.setflags(write=False)
    return QuantizedFactor(integers, fractional_bits,
                           arb((norm_sum, -2 * fractional_bits)), error.upper())


def enclosed_factor_gram(factor, fractional_bits=48, *, backend="flint", digit_bits=20,
                         max_tile_rows=256):
    """Return the exact dyadic Gram of the quantized factor and its error bound.

    If Z is any matrix enclosed by factor, the returned Gram H obeys
    -eta*I <= Z.T @ Z - H <= eta*I. Writing Z = Zhat + E gives the bound
    eta >= 2*||Zhat||_F*||E||_F + ||E||_F**2.
    """
    quantized = quantize_factor(factor, fractional_bits)
    if backend == "flint":
        integers = flint_integer_gram(quantized.integers, max_tile_rows=max_tile_rows)
    elif backend == "float64_limbs":
        integers = exact_integer_gram(quantized.integers, digit_bits=digit_bits,
                                      max_tile_rows=max_tile_rows)
    else:
        raise ValueError("unknown integer product backend")
    columns = integers.ncols()
    gram = arb_mat(columns, columns,
                   [arb((int(integers[i, j]), -2 * fractional_bits))
                    for i in range(columns) for j in range(columns)])
    return gram, quantized.gram_error_upper()
