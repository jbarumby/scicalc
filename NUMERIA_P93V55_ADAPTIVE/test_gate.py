"""Exact rational references for the V.55 reduced Schur verifier."""

from fractions import Fraction as F
import unittest

from flint import arb, arb_mat, ctx, fmpq, fmpq_mat

from .gate import gate


def _fraction(pair):
    return F(int(pair[0]))*F(2)**pair[1]


class GateTests(unittest.TestCase):
    def test_selected_columns_keep_mixed_entries(self):
        with ctx.workprec(512):
            head = fmpq_mat([[4, fmpq(1, 4)], [fmpq(1, 4), 3]])
            c = fmpq_mat([[1, fmpq(-1, 2)], [fmpq(2, 3), 1]])
            w = fmpq(2, 5)
            actual = gate(arb_mat(head), arb_mat(c), arb(w))
            self.assertEqual(actual["status"], "certified")
            small = fmpq_mat([[1, 0], [0, 1]])-w*(c.transpose()*head.solve(c))
            beta = _fraction(actual["reduced_gate_floor_lower_dyadic"])
            minimum_row = min(F(str(small[i, i]))-abs(F(str(small[i, 1-i]))) for i in (0, 1))
            self.assertTrue(0 < beta <= minimum_row)
            updated = head-w*(c*c.transpose())
            absolute = _fraction(actual["whole_head_floor_lower_dyadic"])
            self.assertTrue(0 < absolute <= min(F(str(updated[i, i])) for i in (0, 1)))

    def test_excessive_rank_charge_remains_inconclusive(self):
        with ctx.workprec(512):
            proof = gate(arb_mat([[1, 0], [0, 1]]), arb_mat([[2], [3]]), arb(1))
            self.assertEqual(proof["status"], "inconclusive_reduced_gate")
            self.assertNotIn("whole_head_floor_lower_dyadic", proof)

    def test_zero_rank_certifies_common_head(self):
        with ctx.workprec(512):
            proof = gate(arb_mat([[3, 1], [1, 3]]), arb_mat(2, 0), arb(10))
            self.assertEqual(proof["status"], "certified")
            self.assertIsNone(proof["reduced_gate_floor_lower_dyadic"])
            self.assertEqual(proof["residual_head_floor_lower_dyadic"],
                             proof["whole_head_floor_lower_dyadic"])


if __name__ == "__main__":
    unittest.main()
