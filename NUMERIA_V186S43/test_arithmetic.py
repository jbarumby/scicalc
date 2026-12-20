from fractions import Fraction as F
import unittest

if __package__:
    from . import arithmetic as a
else:
    import arithmetic as a


class ArithmeticTests(unittest.TestCase):
    def test_boundary_signs(self):
        y = F(1, 2)
        self.assertEqual(a.convolution(0, 2, y), F(-3, 16))
        self.assertEqual(a.displacement(0, 2, y), F(9, 8))
        self.assertEqual(a.shift_boundary(0, 2, y), F(9, 8))
        self.assertEqual(a.shift_boundary(2, 0, y), F(-9, 8))
        self.assertEqual(a.displacement(2, 3, y), F(477, 512))
        direct = a.integrate(a.legendre(2) * a.shifted_polynomial(3, -y), y - 1, F(1))
        self.assertEqual(a.rational(a.displacement(2, 3, y)), -6 * direct)
        self.assertNotEqual(a.displacement(2, 3, y, lambda *_: F(0)), a.displacement(2, 3, y))

    def test_exact_displacements_and_grams(self):
        evidence = a.displacement_evidence()
        self.assertEqual(evidence["rational_displacement_checks"], 300)
        self.assertEqual(evidence["rational_gram_checks"], 49)
        self.assertEqual(evidence["rational_pair_displacement_checks"], 784)
        for item in evidence["experimental_rational_displacement_ranks"]:
            for sector in item["sectors"]:
                self.assertEqual(sector["bare_rank"], item["dimension_per_parity"])
                self.assertEqual(sector["boundary_rank"], 2)
        physical = evidence["physical_crosschecks"]
        self.assertEqual(physical["overlaps"], 832)
        self.assertEqual(physical["physical_full_gram"]["entry_overlaps"], 16)
        self.assertEqual(physical["physical_full_gram"]["nonempty_ordered_shift_pairs"], 388)
        for parity in ("even", "odd"):
            witness = physical["rank_witnesses"][parity]
            self.assertLess(int(witness["entry_upper"][0]), 0)
            self.assertEqual(witness["rank"], 2)

    def test_racah_conventions(self):
        self.assertEqual(a.wigner_6j(1, 1, 1, 1, 1, 1), (1, F(1, 36)))
        self.assertEqual(a.wigner_6j(1, 1, 3, 1, 1, 1), (0, F(0)))
        self.assertTrue(a.recoupling(1, 1, 1, 1, 0, 1, 0))
        self.assertTrue(a.recoupling(1, 1, 1, 1, 2, 0, 1))
        evidence = a.angular_evidence()
        self.assertEqual(evidence["cg_wigner_6j_recoupling_checks_exact"], 54)
        self.assertEqual(evidence["gaunt_products_exact"], 36)
        self.assertEqual(len(evidence["gaunt_arb_gauss_checks"]), 3)

    def test_gram_clips_empty_and_restriction(self):
        self.assertIsNone(a.clipped_intersection(0, F(-2), F(-4)))
        y = F(1, 2)
        self.assertEqual(a.pair_gram(0, 0, [(y, F(1))]), a.rational(F(3, 2)))
        self.assertEqual(a.pair_gram(0, 0, [(-y, F(1)), (y, F(1))]), a.rational(F(5)))
        self.assertEqual(a.piecewise_gram(0, 0, [(-y, F(1)), (y, F(1))]), a.rational(F(5)))


if __name__ == "__main__":
    unittest.main()
