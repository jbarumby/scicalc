"""Check the refined deficit bounds and moment completion using exact data."""

from fractions import Fraction as F
from pathlib import Path
import json
import unittest

from flint import acb, arb, ctx

from NUMERIA_P93V85.prime23 import ball, prime_terms

from .moment_budget import budget
from .refine import DENSITY_SCALE, SUBDIVISIONS, _subcells


HERE = Path(__file__).resolve().parent


class RefinementTests(unittest.TestCase):
    def test_subcell_majorant_against_point_evaluation(self):
        with ctx.workprec(192):
            terms = prime_terms()
            for cell, density in _subcells([(84264, 50_000_000)], SUBDIVISIONS):
                for u in (0, F(1, 2), 1):
                    t = ball((cell+u)/F(16*SUBDIVISIONS))
                    direct = (2+arb.pi().log()-acb(arb(1)/4, t/2).digamma().real
                              +sum((g*(w*t).cos() for w, g in terms), arb(0)))
                    self.assertTrue(direct < ball(F(density, DENSITY_SCALE)))

    def test_global_moment_budget_and_local_debit(self):
        refine = json.loads((HERE/"refine.json").read_bytes())
        loc = json.loads((HERE/"localization.json").read_bytes())
        res = budget(refine, loc["ordinary_caps_exact"])
        self.assertEqual(res, json.loads((HERE/"moment_budget.json").read_bytes()))
        quadratic, cubic = res["trials"]
        self.assertFalse(quadratic["exceptional_finite_debit_below_two"])
        self.assertTrue(cubic["exceptional_finite_debit_below_two"])
        self.assertLess(F(cubic["global_exterior_cap_upper_exact"]), F(1953573, 10**6))
        self.assertLess(F(cubic["exceptional_finite_debit_norm_upper_exact"]), F(1990393, 10**6))
        self.assertFalse(res["finite_head_certified"])


if __name__ == "__main__":
    unittest.main()
