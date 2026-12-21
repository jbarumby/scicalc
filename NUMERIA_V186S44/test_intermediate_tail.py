"""Test exact shift replay and the smallest reported simultaneous compression."""

from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from flint import ctx
from AUDIT_REPLAY_FULL import hybrid_tail
from NUMERIA_V186S31.certify import ball

from .intermediate_tail import HYBRID_SOURCE, arch, endpoint, pole_debit, replay_cap, search


HERE = Path(__file__).resolve().parent
S37_ROOT = Path(hybrid_tail.__file__).resolve().parents[1]


class IntermediateTailTest(unittest.TestCase):
    def load_source(self):
        payload = json.loads((S37_ROOT/HYBRID_SOURCE).read_bytes())
        return F(payload["width_exact"]), payload["spatial_schur"]

    def test_spatial_rows_use_the_stored_witness(self):
        width, source = self.load_source()
        with ctx.workprec(384):
            cap, data = replay_cap(width, source)
            self.assertEqual(cap, F(source["common_threshold_cap_exact"]))
            self.assertEqual(data["shift_thresholds_verified"], 26)
            self.assertEqual(data["cells_verified"], 4096)
            self.assertEqual(data["prime_powers"][-1], 23)
            source["maximum_rows"][0] += 1
            with self.assertRaises(ArithmeticError):
                replay_cap(width, source)

    def test_pole_budget_depends_on_J_and_parity(self):
        width, _ = self.load_source()
        with ctx.workprec(384):
            self.assertEqual(pole_debit(width, 544, 0), 0)
            self.assertTrue(0 < pole_debit(width, 550, 1) < pole_debit(width, 544, 1))

    def test_replay_smallest_J_in_both_parities(self):
        width, source = self.load_source()
        stored = json.loads((HERE/"INTERMEDIATE_TAIL.json").read_bytes())
        cut = stored["smallest_simultaneously_certified_J_on_grid"]
        self.assertEqual(cut, 544)
        self.assertEqual(stored["historical_cut_N_per_parity"], 1050)
        with ctx.workprec(stored["precision_bits"]):
            cap, _ = replay_cap(width, source)
            for p, name in enumerate(("even", "odd")):
                with self.subTest(parity=name):
                    comparison = next(x for x in stored["compression_certificates"]
                                      if x["parity"] == name and x["legendre_cut_per_parity"] == cut)
                    record = search(width, cut, p, cap, arch(0).lower())
                    self.assertEqual(record, comparison)
                    self.assertTrue(endpoint(record["physical_compression_floor_lower"])
                                    > ball((F("0.000481"), F("0.001401"))[p]))
                    self.assertTrue(record["compression_certified"])
        for flag in ("head_tail_coupling_certified", "full_N1050_schur_certified",
                     "L2_certified", "L3_certified", "RH_certified"):
            self.assertFalse(stored[flag])


if __name__ == "__main__":
    unittest.main()
