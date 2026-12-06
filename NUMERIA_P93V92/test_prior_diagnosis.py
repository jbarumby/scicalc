import shutil
import tempfile
import unittest
from pathlib import Path

from .audit_prior_diagnosis import audit

EVIDENCE = Path(__file__).resolve().parent / "evidence" / "v91-diagnosis"


class PriorDiagnosisTests(unittest.TestCase):
    def test_pinned_evidence_and_limits(self):
        result = audit(EVIDENCE)
        self.assertTrue(result["all_pinned_hashes_verified"])
        self.assertFalse(result["interpretation"]["crossing_23_certified"])
        self.assertFalse(result["interpretation"]["global_riemann_hypothesis_certified"])
        self.assertEqual(result["source_contribution_breakdown"]["status"],
                         "not_in_archived_diagnosis")
        self.assertEqual([len(p["modes"]) for p in result["parities"]], [5, 5])

    def test_tampered_diagnostic_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / "artifact"
            shutil.copytree(EVIDENCE, target)
            with (target / "diagnosis.json").open("a") as f:
                f.write(" ")
            with self.assertRaisesRegex(ValueError, "hash mismatch"):
                audit(target)


if __name__ == "__main__":
    unittest.main()
