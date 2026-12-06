import shutil
import tempfile
import unittest
from pathlib import Path

from .audit_completed_run import audit

EVIDENCE = Path(__file__).resolve().parent / "evidence" / "v91-completed-run"


class CompletedRunAuditTests(unittest.TestCase):
    def test_pinned_successful_run_is_only_partially_certifying(self):
        result = audit(EVIDENCE)
        self.assertTrue(result["all_pinned_hashes_verified"])
        self.assertEqual(result["provenance"]["workflow_conclusion"], "success")
        self.assertTrue(result["refined_gram"]["both_gram_spaces_certified"])
        self.assertFalse(result["refined_gram"]["finite_head_certified"])
        self.assertFalse(result["joint"]["all_small_prefixes_certified"])
        self.assertFalse(result["joint"]["crossing_certified"])
        self.assertTrue(result["interpretation"]["moment_gate_inconclusive_is_not_proof_of_negative_form"])
        self.assertEqual(len(result["joint"]["parities"]), 2)

    def test_tampered_run_output_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / "artifact"
            shutil.copytree(EVIDENCE, target)
            with (target / "joint-schur.json").open("a") as f:
                f.write(" ")
            with self.assertRaisesRegex(ValueError, "hash mismatch"):
                audit(target)


if __name__ == "__main__":
    unittest.main()
