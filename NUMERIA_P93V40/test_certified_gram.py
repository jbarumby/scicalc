"""Exact arithmetic checks for the tiled Gram proof kernel."""

import unittest

from flint import arb, arb_mat, ctx, fmpq, fmpq_mat
import numpy as np

from .certified_gram import (
    enclosed_factor_gram, exact_float64_tile, exact_integer_gram, quantize_factor,
)


def _reference_dot(left, right):
    return [[sum(int(left[k, i]) * int(right[k, j]) for k in range(left.shape[0]))
             for j in range(right.shape[1])] for i in range(left.shape[1])]


class CertifiedGramTests(unittest.TestCase):
    def test_exact_rectangular_tile_with_cancellation(self):
        p = (1 << 25) - 17
        left = np.array([[p, -p], [-p + 1, p - 2], [p, -1]], dtype=np.int64)
        right = np.array([[p, 7, -p], [p - 1, 0, p], [-p + 2, -31, p]], dtype=np.int64)
        self.assertEqual(exact_float64_tile(left, right).tolist(), _reference_dot(left, right))

    def test_reject_sums_that_exceed_binary64_even_if_signed_total_cancels(self):
        left = np.array([[1 << 26], [-(1 << 26)]], dtype=np.int64)
        right = np.array([[1 << 26], [1 << 26]], dtype=np.int64)
        self.assertEqual(_reference_dot(left, right), [[0]])
        with self.assertRaises(OverflowError):
            exact_float64_tile(left, right)
        extreme = np.array([[-(1 << 63)]], dtype=np.int64)
        self.assertEqual(exact_float64_tile(extreme, np.zeros((1, 1), dtype=np.int64)).tolist(),
                         [[0]])

    def test_multiple_limbs_reconstruct_int64_extremes_exactly(self):
        bottom, top = -(1 << 63), (1 << 63) - 1
        values = np.array([[bottom, top], [top, 1], [137, -93]], dtype=np.int64)
        reference = _reference_dot(values, values)
        for digit_bits in (13, 20, 26):
            actual = exact_integer_gram(values, digit_bits=digit_bits, max_tile_rows=2)
            self.assertEqual([[int(actual[i, j]) for j in range(2)] for i in range(2)],
                             reference)

    def test_midpoint_ties_and_frobenius_norm(self):
        with ctx.workprec(128):
            row = [arb("1.25"), arb("-1.25"), arb("1.75"), arb("-1.75")]
            quantized = quantize_factor(arb_mat([row]), 1)
            self.assertEqual(quantized.integers.tolist(), [[2, -2, 4, -4]])
            self.assertEqual(quantized.approximation_frobenius_squared, arb(10))
            self.assertEqual(quantized.error_frobenius_squared_upper, arb(1) / 4)

    def test_directed_error_contains_rational_gram_in_independent_directions(self):
        with ctx.workprec(192):
            balls = arb_mat([[arb("1.02", "0.01"), arb("-1.206", "0.008")],
                             [arb("0.151", "0.003"), arb("0.838", "0.006")]])
            source = fmpq_mat([[fmpq(103, 100), fmpq(-121, 100)],
                              [fmpq(15, 100), fmpq(835, 1000)]])
            for i in range(2):
                for j in range(2):
                    self.assertTrue(balls[i, j].contains(source[i, j]))
            gram, eta = enclosed_factor_gram(balls, 9, digit_bits=4, max_tile_rows=1)
            limb_gram, limb_eta = enclosed_factor_gram(balls, 9, backend="float64_limbs",
                                                      digit_bits=4, max_tile_rows=1)
            self.assertEqual(gram, limb_gram)
            self.assertEqual(eta, limb_eta)
            reference = source.transpose() * source
            difference = arb_mat([[arb(reference[i, j])-gram[i, j] for j in range(2)]
                                  for i in range(2)])
            for x in range(-5, 6):
                for y in range(-5, 6):
                    column = arb_mat([[x], [y]])
                    deviation = (column.transpose() * difference * column)[0, 0]
                    self.assertLessEqual(abs(deviation).upper(), eta * (x*x + y*y))

    def test_exact_grid_has_zero_gram_error(self):
        with ctx.workprec(128):
            factor = arb_mat([[arb(2)**-31, 0], [arb(2)**-30, arb(2)**-22]])
            gram, error = enclosed_factor_gram(factor, 48, digit_bits=20)
            self.assertEqual(gram, factor.transpose() * factor)
            self.assertTrue(error.is_zero())


if __name__ == "__main__":
    unittest.main()
