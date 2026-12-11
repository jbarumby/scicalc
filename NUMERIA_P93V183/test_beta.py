from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from NUMERIA_P93V183.beta import BETA_PATH, BITS, LOCALIZED, audit_omissions, historical_beta, localized_debits


class HistoricalBudgetTests(TestCase):
    def test_exact_beta_and_omission_accounting(self):
        beta = historical_beta()
        self.assertTrue(beta["exact_arb_and_archived_mpfr_checks"])
        self.assertFalse(beta["v182_coefficient_binding_verified"])
        self.assertEqual(len(beta["bands"]), 7)
        self.assertGreater(F(beta["common_tail_floor_exact"]), 0)
        self.assertLess(F(beta["conditional_joint_upper_exact"]), F(1, 10**214))

        omissions = audit_omissions()
        a = set(omissions["analytic_panel_ids"])
        l = set(omissions["localized_panel_ids"])
        b = set(omissions["reported_assembled_panel_ids"])
        self.assertEqual((len(a), len(l), len(b)), (95, 6, 248))
        self.assertEqual(len(a | l | b), 349)
        self.assertIn(109, b)
        self.assertLess(F(omissions["analytic_joint_upper_exact"]), F(2, 10**29))
        self.assertFalse(omissions["localized_node_receipts_replayed"])
        self.assertTrue(omissions["historical_full_gl_error_retained"])
        self.assertEqual(omissions["placement"]["affected_blocks"], ["preconditioned_cross", "trailing_diagonal"])

    def test_modified_historical_evidence_rejected(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "modified.json"
            path.write_bytes(BETA_PATH.read_bytes()+b"\n")
            with self.assertRaisesRegex(ArithmeticError, "artifact digest"):
                historical_beta(path)

    def test_localized_caps_count_once_and_require_every_node(self):
        receipts = {(p, i): [(0, 0, 0)] * 144 for p in (0, 1) for i in LOCALIZED}
        receipts[0, 103][0] = (1 << 700, 1 << 700, 1 << 700)
        result = localized_debits(receipts)
        self.assertEqual(result[0]-result[1], F(2**2101, 2**(3*BITS)))
        receipts[0, 103].pop()
        with self.assertRaisesRegex(ArithmeticError, "all GL144 nodes"):
            localized_debits(receipts)
        receipts[0, 103].append((1 << BITS, 1 << BITS, 1 << BITS))
        with self.assertRaisesRegex(ArithmeticError, "combined omission cap exceeded"):
            localized_debits(receipts)
