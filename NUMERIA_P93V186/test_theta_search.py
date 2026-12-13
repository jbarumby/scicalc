from fractions import Fraction as F
from unittest import TestCase

from flint import arb, arb_mat, ctx

from .theta_search import HEAD_SUMMARY, search_theta, verify_head_summary


class ThetaSearchTests(TestCase):
    def test_strict_pass_and_exact_degeneracy(self):
        with ctx.workprec(768):
            square = arb_mat([[1]])
            result = search_theta(arb_mat([[arb(9)/4]]), (square, square), F(1, 2), 1, 0, scale=100)
        self.assertEqual(result["largest_certified_theta_on_search_path_exact"], "49/100")
        self.assertEqual(result["adjacent_upper_trial_theta_exact"], "1/2")
        self.assertEqual(result["upper_trial_status"], "inconclusive")
        self.assertFalse(result["scalar_minorant_threshold_bracketed"])

    def test_negative_upper_minorant_is_not_a_failed_physical_test(self):
        with ctx.workprec(768):
            square = arb_mat([[1]])
            result = search_theta(arb_mat([[2]]), (square, square), F(1, 2), 1, 0, scale=100)
        self.assertEqual(result["largest_certified_theta_on_search_path_exact"], "43/100")
        self.assertEqual(result["upper_trial_status"], "negative_scalar_schur_minorant")
        self.assertTrue(result["scalar_minorant_threshold_bracketed"])
        self.assertEqual(set(result["upper_trial_negative_determinant_upper_dyadic"]),
                         {"arb_gram", "integer_gram"})

    def test_pinned_historical_head_summary(self):
        verify_head_summary(HEAD_SUMMARY)
