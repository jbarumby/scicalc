"""Check the frozen handoff and the exact Schur certificate's key inequalities."""

from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from .closure_audit import verify_closure_snapshot
from .symbol_bounds import verify_symbol_caps


CERTIFICATE = Path(__file__).with_name("schur.json")


class SchurAuditTests(unittest.TestCase):
    def test_v84_sources_and_initial_pins(self):
        record = verify_closure_snapshot()
        self.assertGreaterEqual(len(record["v84_baseline_file_sha256"]), 20)

    def test_directed_real_symbol_cover(self):
        self.assertEqual(verify_symbol_caps()[-1], 12)

    def test_published_rational_comparison(self):
        data = json.loads(CERTIFICATE.read_bytes())
        self.assertTrue(data["loewner_dominates_v81_sufficient_head"])
        self.assertFalse(data["prime_19_crossing_certified"])
        self.assertLess(F(data["localization_c_exact"]), F(71, 40))
        for sector in data["states"]:
            self.assertGreater(F(sector["tail_floor_lower_exact"]), F(227, 1000))
            self.assertLess(F(sector["elimination_norm_upper_exact"]), F(13, 10**24))
            self.assertGreater(F(sector["dominant_gram_improvement_factor_lower_exact"]), 4_000_000)
            for row in sector["bands"]:
                self.assertLessEqual(F(row["new_gram_coefficient_upper_exact"]),
                                     F(row["old_gram_coefficient_upper_exact"]))
