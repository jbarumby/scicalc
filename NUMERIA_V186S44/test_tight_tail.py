"""Controls for the asymmetric outcome at J=543."""

import json
from pathlib import Path
import unittest

from flint import ctx
from AUDIT_REPLAY_FULL import hybrid_tail
from NUMERIA_V186S31.certify import ball

from .tight_tail import certify, derivative_upper
from .intermediate_tail import endpoint


ROOT = Path(hybrid_tail.__file__).resolve().parents[1]
HERE = Path(__file__).resolve().parent


class TightTailTest(unittest.TestCase):
    def test_generated_certificate_matches_in_both_parities(self):
        stored = json.loads((HERE/"TIGHT_TAIL.json").read_bytes())
        self.assertEqual(certify(ROOT, stored["precision_bits"]), stored)
        even, odd = stored["parities"]
        self.assertFalse(even["compression_certified"])
        self.assertTrue(odd["compression_certified"])
        self.assertTrue(endpoint(odd["physical_compression_floor_lower"]) > ball("0.00056484"))
        for key in ("compression_certified_in_both_parities", "head_tail_coupling_certified",
                    "full_N1050_schur_certified", "L2_certified", "L3_certified", "RH_certified"):
            self.assertFalse(stored[key])

    def test_derivative_band_domain(self):
        with ctx.workprec(384):
            self.assertTrue(derivative_upper(630, 694) > ball("0.0015"))
            for s,r in ((0, 1), (700, 600), (640, 640)):
                with self.assertRaises(ArithmeticError):
                    derivative_upper(s,r)


if __name__ == "__main__":
    unittest.main()
