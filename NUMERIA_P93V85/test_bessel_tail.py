import unittest
from fractions import Fraction

from flint import acb, arb, ctx

from NUMERIA_P93V81.quadrature import ball

from .bessel_tail import band_concentrations_upper, reproduce


def _value(pair):
    return Fraction(int(pair[0])) * Fraction(2)**pair[1]


class BesselTailTests(unittest.TestCase):
    def test_evanescent_trace_dominates_independent_acb_integration(self):
        width, left, right = Fraction(7, 5), Fraction(1, 2), Fraction(5, 4)
        split = 4
        with ctx.workprec(256):
            a = ball(width)
            for p, upper in enumerate(band_concentrations_upper(width, split, left, right)):
                def density(t, _analytic):
                    x = a * t
                    terms = []
                    for n in range(2 * split + p, 2 * split + p + 6, 2):
                        j = (arb.pi() / (2 * x)).sqrt() * x.bessel_j(arb(2*n + 1) / 2)
                        terms.append((2*n + 1) * j**2)
                    return (2 * a / arb.pi()) * sum(terms)

                partial_trace = acb.integral(density, acb(ball(left)), acb(ball(right)),
                                             rel_tol=arb("1e-45"))
                self.assertTrue(upper.is_exact())
                self.assertTrue(partial_trace.imag.contains(0))
                self.assertGreater(partial_trace.real, 0)
                self.assertGreater(upper, partial_trace.real)

    def test_archived_budget_improvement_and_separate_parities(self):
        report = reproduce()
        top = report["bands"][-1]
        self.assertEqual((top["left"], top["right"]), (4250, 4500))
        even, odd = top["parities"]
        self.assertLess(_value(even["bessel_concentration_upper_dyadic"]), Fraction("5.217e-50"))
        self.assertLess(_value(odd["bessel_concentration_upper_dyadic"]), Fraction("2.922e-50"))
        self.assertGreater(_value(even["concentration_gain_lower_dyadic"]), 1_600_000)
        self.assertGreater(_value(odd["concentration_gain_lower_dyadic"]), 3_000_000)
        self.assertGreater(_value(report["tail_floor_improvement_lower_dyadic"]), 0)
        self.assertTrue(all(row["schur_debit_improved_over_v81"]
                            for band in report["bands"] for row in band["parities"]))

    def test_declines_outside_evanescent_range_and_empty_bands(self):
        with self.assertRaisesRegex(ValueError, "evanescent"):
            band_concentrations_upper(2, 4, 2, 4)
        with self.assertRaises(ValueError):
            band_concentrations_upper(1, 4, 3, 3)


if __name__ == "__main__":
    unittest.main()
