"""Exact controls for the directed historical bridge."""
import unittest
from fractions import Fraction

from bridge_audit import GRID_BITS, WORK_BITS, gram_bound, metric_floor, positive_bareiss, round_dyadic


class BridgeTest(unittest.TestCase):
    def test_negative_dyadic_rounds_outward(self):
        self.assertEqual(round_dyadic([-9, -3], 0, False), -2)
        self.assertEqual(round_dyadic([-9, -3], 0, True), -1)

    def test_gram_interval_product_crosses_zero(self):
        self.assertEqual(gram_bound([[(-2, 1), (3, 5)]]), [[(0, 4), (-10, 5)], [(-10, 5), (9, 25)]])

    def test_shifted_positive_check_does_not_certify_a_shift_of_two(self):
        matrix = [[100, 99], [99, 100]]
        self.assertTrue(positive_bareiss(matrix, 0))
        self.assertFalse(positive_bareiss(matrix, 1))
        self.assertFalse(positive_bareiss(matrix, 2))

    def test_metric_floor_uses_directed_upper_gram_endpoint(self):
        scale = 1 << (2 * GRID_BITS)
        lower, upper, radius, _ = metric_floor([[(scale // 4, scale // 2)]])
        self.assertLess(Fraction(lower, 1 << WORK_BITS), Fraction(1, 2))
        self.assertGreaterEqual(Fraction(upper, 1 << WORK_BITS), Fraction(3, 4))
        self.assertGreater(radius, 0)

    def test_wide_gram_does_not_create_a_positive_floor(self):
        scale = 1 << (2 * GRID_BITS)
        lower, _, _, _ = metric_floor([[(0, scale)]])
        self.assertLess(lower, 0)


if __name__ == "__main__":
    unittest.main()
