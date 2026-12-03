"""Check the V77 floor comparisons and the refined directional budget."""

from fractions import Fraction
import json
from pathlib import Path
from unittest import TestCase

from NUMERIA_P93V75.bridge import BETA
from NUMERIA_P93V77.directional import B, BRIDGE, HMAX, K, MU, TAU

from .directional_budget import head_budget, vector_budget


def _archived_alpha():
    path = Path(__file__).with_name("evidence") / "v78" / "crossing.json"
    crossing = json.loads(path.read_text())
    return min(Fraction(int(mantissa)) * Fraction(2)**exponent for mantissa, exponent in
               (row["whole_head_floor_lower_dyadic"] for row in crossing["finite_heads"]))


class DirectionalBudgetTests(TestCase):
    def test_actual_v78_alpha_gives_the_v77_comparison(self):
        alpha = _archived_alpha()
        report = head_budget(alpha)
        scalar = report["scalar_v77"]
        directional = report["directional_v77_uniform_budget"]
        self.assertEqual(Fraction(scalar["ratio_increment_exact"]), BRIDGE * alpha / (2 * K))
        self.assertEqual(Fraction(directional["ratio_increment_exact"]), alpha / (2 * (2 * B + 4 * B * TAU**2)))
        self.assertLess(Fraction(directional["ratio_increment_exact"]), Fraction(scalar["ratio_increment_exact"]))
        self.assertEqual(Fraction(directional["adjusted_head_floor_lower_exact"]), alpha / 2)
        self.assertEqual(scalar["adjusted_window_floor_lower_exact"], directional["adjusted_window_floor_lower_exact"])

    def test_constant_direction_uses_the_refined_debit(self):
        alpha, h = _archived_alpha(), Fraction("1e-83")
        report = vector_budget(alpha, h, 220, BETA)
        factor = Fraction(report["tail_young_head_factor_exact"])
        self.assertEqual(factor, MU / (MU - 2 * h * B))
        self.assertEqual(Fraction(report["head_debit_per_ratio_increment_exact"]),
                         factor * (Fraction(17, 16) * 220 + 17 * B * BETA / MU))
        self.assertTrue(report["sufficient_inequality_passed"])
        self.assertLess(Fraction(report["head_debit_per_ratio_increment_exact"]), 248)
        self.assertFalse(vector_budget(alpha, h, B, BETA)["sufficient_inequality_passed"])

    def test_checks_dilation_and_exact_positive_inputs(self):
        self.assertEqual(Fraction(head_budget(1)["scalar_v77"]["ratio_increment_exact"]), HMAX)
        with self.assertRaises(ValueError):
            vector_budget(1, 2 * HMAX, 220, BETA)
        with self.assertRaises(ValueError):
            vector_budget(1, HMAX, 220, BETA, s=0)
        with self.assertRaises(ValueError):
            head_budget(0.1)
