"""Exercise exact transfer against the archived V78 plan."""

from copy import deepcopy
from fractions import Fraction as F
import json
from pathlib import Path
from unittest import TestCase

from .reserve import HMAX, LOSS, OMEGA, S, STOP, directional_gl120_bounds, reserve


PLAN = Path(__file__).with_name("evidence") / "v78" / "assembled" / "plan.json"


class ReserveTests(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads(PLAN.read_text(encoding="utf-8"))
        cls.width = cls.data["width_exact"]

    def test_reduces_the_scalar_charge_with_archived_margins(self):
        floor = F("1e-80")
        result = reserve(self.data, self.width, floor)
        self.assertEqual(result["loss_per_ratio_increment"], 103528)
        self.assertEqual(F(result["ratio_increment_exact"]), floor / (2 * LOSS))
        self.assertEqual(F(result["width_increment_exact"]), F(self.width) * floor / (2 * LOSS))
        self.assertEqual(F(result["new_floor_lower_exact"]), floor / 2)
        self.assertEqual(F(result["ratio_increment_cap_exact"]), HMAX)
        self.assertFalse(result["prime19_crossing_certified"])

    def test_has_separate_caps_for_table_and_binet_reserves(self):
        for field, scale in (
            ("minimum_listed_lower_dyadic", STOP),
            ("minimum_omitted_lower_dyadic", STOP),
            ("tail_margin_lower_dyadic", OMEGA),
        ):
            with self.subTest(field=field):
                changed = deepcopy(self.data)
                changed["spectral_certificate"][field] = ["1", -200]
                result = reserve(changed, self.width, F("1e-20"))
                cap = F(2)**-200 / (S * scale)
                self.assertEqual(F(result["ratio_increment_cap_exact"]), cap)
                self.assertEqual(F(result["ratio_increment_exact"]), cap)

    def test_refuses_wrong_window_or_open_input(self):
        for field, value in (
            ("status", "inconclusive"),
            ("start", 4501),
            ("stop", 1_499_999),
            ("table_sha256", "a" * 64),
            ("minimum_omitted_lower_dyadic", ["0", 0]),
            ("tail_margin_lower_dyadic", ["1", True]),
        ):
            with self.subTest(field=field):
                changed = deepcopy(self.data)
                changed["spectral_certificate"][field] = value
                with self.assertRaises(ArithmeticError):
                    reserve(changed, self.width, F("1e-80"))
        with self.assertRaises(ArithmeticError):
            reserve(self.data, F(self.width) + F("1e-20"), F("1e-80"))
        with self.assertRaises(ArithmeticError):
            reserve(self.data, self.width, F(0))

    def test_directional_envelope_uses_new_error_budget(self):
        result = directional_gl120_bounds()
        expected = F(16, 3 * 4**240) * (16 * 10**4 + (4500 - 16) * 10**42)
        self.assertEqual(result["quadrature_order"], 120)
        self.assertEqual(result["rho"], 4)
        self.assertEqual(F(result["entry_error_upper_exact"]), expected)
        self.assertLess(expected, F("1e-98"))
