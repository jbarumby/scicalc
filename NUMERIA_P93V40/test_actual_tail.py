"""Directed checks for the exact-form tail and its spatial prime bound."""

from fractions import Fraction
import unittest

from flint import acb, arb, ctx

from .actual_tail import certify, prime_row_bound
from .assembly import WIDTH
from .transfer import ball


def _dyadic(pair):
    m, e = pair
    return Fraction(int(m)) * Fraction(2)**e


class ActualTailTests(unittest.TestCase):
    def test_spatial_prime_bound_includes_boundary_translation(self):
        with ctx.workprec(512):
            count, slack = prime_row_bound(WIDTH)
            self.assertEqual(count, 21)
            self.assertTrue(slack > ball("0.05014"))
            with self.assertRaisesRegex(ArithmeticError, "prime row cap"):
                prime_row_bound(WIDTH, Fraction(43, 10))

    def test_archimedean_bounds_by_direct_digamma(self):
        record = certify()
        low = _dyadic(record["archimedean_global_lower_dyadic"])
        high = _dyadic(record["archimedean_far_lower_dyadic"])
        with ctx.workprec(768):
            z = arb(1) / 4
            self.assertTrue(z.digamma() - arb.pi().log() > ball(low))
            for t in (820, 851, 1_000_000):
                direct = acb(z, arb(t)/2).digamma().real - arb.pi().log()
                self.assertTrue(direct > ball(high))

    def test_600_mode_tail_already_has_positive_floor(self):
        record = certify()
        self.assertEqual(record["prime_powers"], [2, 3, 4, 5, 7, 8, 9, 11, 13, 16])
        for row in record["sectors"]:
            self.assertTrue(row["tail_positive"])
            self.assertGreater(_dyadic(row["exact_weil_tail_lower_dyadic"]), Fraction("0.471"))
            self.assertLess(_dyadic(row["low_frequency_concentration_upper_dyadic"]),
                            Fraction("1.023e-11"))
        self.assertTrue(all(not row["tail_positive"] for row in certify(10)["sectors"]))


if __name__ == "__main__":
    unittest.main()
