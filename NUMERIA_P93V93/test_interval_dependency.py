import unittest
from fractions import Fraction

from NUMERIA_P93V93.audit_interval_dependency import (
    dyadic,
    expanded,
    interval,
    matrix_radius_metrics,
    overlap,
    sqrt_upper_dyadic,
    verify_uniform_gl_error,
)


class DyadicTests(unittest.TestCase):
    def test_signed_dyadic_decoding_is_exact(self):
        self.assertEqual(dyadic(["-13", -4]), Fraction(-13, 16))
        self.assertEqual(dyadic(["7", 2]), Fraction(28, 1))

    def test_gl_verifier_refuses_precision_above_project_cap(self):
        with self.assertRaises(ValueError):
            verify_uniform_gl_error({"bits": 769})

    def test_interval_rejects_reversed_endpoints(self):
        with self.assertRaises(ValueError):
            interval([["2", -3], ["1", -3]])

    def test_matrix_radius_is_exact(self):
        matrix = [[[['0', 0], ['1', 0]]]]
        metrics = matrix_radius_metrics(matrix, [0], [0])
        self.assertEqual(metrics["entry_count"], 1)
        self.assertEqual(dyadic(metrics["max_radius_dyadic"]), Fraction(1, 2))
        self.assertEqual(Fraction(metrics["frobenius_radii_squared_exact"]), Fraction(1, 4))

    def test_dyadic_sqrt_is_an_upper_bound(self):
        value = Fraction(2, 9)
        upper = dyadic(sqrt_upper_dyadic(value, precision=24))
        self.assertGreaterEqual(upper * upper, value)
        tighter = upper - Fraction(1, 1 << 24)
        self.assertLess(tighter * tighter, value)

    def test_error_expansion_and_closed_interval_overlap(self):
        left = (Fraction(0), Fraction(1, 8))
        right = (Fraction(1, 4), Fraction(1, 2))
        self.assertFalse(overlap(left, right))
        self.assertTrue(overlap(expanded(left, Fraction(1, 8)), right))


if __name__ == "__main__":
    unittest.main()
