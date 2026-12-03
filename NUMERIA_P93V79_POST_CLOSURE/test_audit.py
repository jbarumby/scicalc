"""Adversarial checks on the pinned artifacts and the exact 19 preflight."""

from copy import deepcopy
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from NUMERIA_P93V75.bridge import bind
from NUMERIA_P93V76.stability import log

from .audit import ARCHIVES, ROOT, authenticate, dyadic_floor, floors, verified_zip, verify_public_v77
from .next_nineteen import feasibility


class AuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.closure, cls.plan, _, cls.heads, _ = authenticate()

    def test_final_floor_and_quantitative_bridge(self):
        self.assertGreater(self.heads[0], Fraction(1, 10**80))
        self.assertGreater(self.heads[1], self.heads[0])
        verified = bind(self.plan)
        self.assertEqual(Fraction(verified["coercivity_factor"]), Fraction(256000000, 256032001))

    def test_public_v77_constants_match_the_two_archived_files(self):
        self.assertEqual(verify_public_v77(), "0a968d6b90e3a521982a2f51c485f7a6e502f4a5dc9eea1a3693bd087c5b7f55")

    def test_incomplete_or_nonpositive_heads_do_not_supply_a_floor(self):
        for mutation in ("dimension", "sector status", "not positive", "wrong scope"):
            broken = deepcopy(self.closure)
            if mutation == "dimension":
                broken["cut_per_parity"] = 3000
            if mutation == "sector status":
                broken["finite_heads"][1]["status"] = "inconclusive"
            if mutation == "not positive":
                broken["finite_heads"][0]["whole_head_floor_lower_dyadic"] = ["0", 0]
                broken["finite_heads"][0]["residual_head_floor_lower_dyadic"] = ["0", 0]
            if mutation == "wrong scope":
                broken["global_riemann_hypothesis_certified"] = True
            with self.subTest(mutation=mutation), self.assertRaises(ArithmeticError):
                floors(broken)

    def test_transport_tampering_with_valid_zip_is_rejected(self):
        name = "v78-final.zip"
        raw = (ROOT / "evidence" / "archives" / name).read_bytes()
        with TemporaryDirectory() as temp:
            path = Path(temp) / name
            path.write_bytes(raw + b"extra bytes after the ZIP")
            with self.assertRaisesRegex(ArithmeticError, "transport SHA-256"):
                verified_zip(path, ARCHIVES[name][1])

    def test_trial_cut_is_positive_but_not_a_crossing_certificate(self):
        result = feasibility()
        a = Fraction(result["trial_half_width_exact"])
        self.assertLess(log(19)[1], 2*a)
        self.assertLess(2*a, log(23)[0])
        self.assertGreater(dyadic_floor(result["edge_binet_slack_lower_dyadic"]), 0)
        self.assertLess(dyadic_floor(result["concentration_upper_dyadic"]), Fraction(1, 10**34))
        self.assertFalse(result["crossing_certified"])


if __name__ == "__main__":
    unittest.main()
