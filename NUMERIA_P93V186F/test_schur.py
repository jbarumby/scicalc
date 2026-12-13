import unittest
from fractions import Fraction as F

from flint import arb, arb_mat, ctx, fmpq, fmpq_mat

from NUMERIA_P93V186F.schur import (
    Shifted, dyadic_proposal, exact_ldl, interval_ldl, join, physical_shift,
    positivity, rational, residual_schur, scalar_schur,
)


def exact_matrix(rows):
    return fmpq_mat([[rational(x) for x in row] for row in rows])


def fixture():
    factor = exact_matrix([[2, 1, 0], [0, 1, 1], [0, 0, 1]])
    physical = exact_matrix([[4, 1, -1], [1, 3, 1], [-1, 1, 5]])
    head = factor.transpose() * physical * factor
    cross = factor.transpose() * exact_matrix([[1, "1/4"], ["1/2", "-1/2"], ["3/4", 1]])
    tail = exact_matrix([[4, "-1/2"], ["-1/2", 4]])
    gram = exact_matrix([["3/4", "1/8"], ["1/8", "7/8"]])
    return head, cross, tail, factor, gram


class PhysicalSchurTests(unittest.TestCase):
    def test_matrix_shift_and_independent_exact_paths(self):
        with ctx.workprec(192):
            head, cross, tail, factor, gram = fixture()
            blocks = physical_shift(arb_mat(head), arb_mat(cross), arb_mat(tail), factor, arb_mat(gram),
                                    F(1), head_debit=F(1, 64), tail_debit=F(1, 128))
            a = head - factor.transpose() * factor - exact_matrix([["1/64", 0, 0], [0, "1/64", 0], [0, 0, "1/64"]])
            d = tail - gram - exact_matrix([["1/128", 0], [0, "1/128"]])
            self.assertEqual(blocks.head, arb_mat(a))
            self.assertEqual(blocks.tail, arb_mat(d))
            expected = exact_matrix([[a[0, 0], a[0, 1], a[0, 2], cross[0, 0], cross[0, 1]],
                                     [a[1, 0], a[1, 1], a[1, 2], cross[1, 0], cross[1, 1]],
                                     [a[2, 0], a[2, 1], a[2, 2], cross[2, 0], cross[2, 1]],
                                     [cross[0, 0], cross[1, 0], cross[2, 0], d[0, 0], d[0, 1]],
                                     [cross[0, 1], cross[1, 1], cross[2, 1], d[1, 0], d[1, 1]]])
            self.assertEqual(join(blocks), arb_mat(expected))
            self.assertTrue(exact_ldl(expected).certified)
            self.assertTrue(interval_ldl(join(blocks)).certified)
            proposal = dyadic_proposal(arb_mat(a.solve(cross)), 32)
            schur, leading = residual_schur(blocks, proposal, F(1, 10))
            self.assertTrue(leading.certified)
            self.assertTrue(positivity(schur).certified)
            exact_schur = d - cross.transpose() * a.solve(cross)
            discrepancy = arb_mat(exact_schur) - schur
            self.assertTrue(all(abs(value) < arb("1e-15") for value in discrepancy.entries()))
            self.assertTrue(discrepancy[0, 0] >= 0)

    def test_full_metric_prevents_false_positive(self):
        blocks = physical_shift(arb_mat([[3]]), arb_mat([[0]]), arb_mat([[2]]), exact_matrix([[2]]),
                                arb_mat([[1]]), 1)
        gate = positivity(join(blocks))
        self.assertFalse(gate.certified)
        self.assertEqual(gate.first_unresolved_index, 0)
        self.assertTrue(positivity(arb_mat([[2, 0], [0, 1]])).certified)

    def test_scalar_preserves_new_metric(self):
        result, lead = scalar_schur(arb_mat([[1]]), arb_mat([[3]]), arb_mat([["1/2"]]),
                                    1, 2, 3, 0, 0)
        self.assertEqual(lead, fmpq(3, 2))
        self.assertTrue(result[0, 0].contains(arb(fmpq(11, 6))))

    def test_proposal_and_interval_failure_are_inconclusive(self):
        wide = Shifted(arb_mat([[arb(1, 2)]]), arb_mat([[0]]), arb_mat([[1]]))
        result, gate = residual_schur(wide, exact_matrix([[0]]), F(1, 2))
        self.assertIsNone(result)
        self.assertFalse(gate.certified)
        good = arb_mat([[4, 1], [1, 2]])
        self.assertTrue(positivity(good, witness=exact_matrix([[1, "-1/4"], [0, 1]])).certified)
        self.assertFalse(positivity(good, witness=exact_matrix([[1, 0], [0, 0]])).certified)
        with self.assertRaises(ArithmeticError):
            physical_shift(arb_mat([[1]]), arb_mat([[0]]), arb_mat([[1]]), exact_matrix([[0]]),
                           arb_mat([[1]]), 0)
        with self.assertRaises(TypeError):
            scalar_schur(arb_mat([[1]]), arb_mat([[3]]), arb_mat([[1]]), 0.5, 2, 3, 0, 0)


if __name__ == "__main__":
    unittest.main()
