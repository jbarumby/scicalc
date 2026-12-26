import unittest
from unittest.mock import patch

from flint import arb, arb_mat, ctx

from r5 import signed_block, metric, woodbury


class SignedFold(unittest.TestCase):
    def setUp(self):
        ctx.prec = 512

    def test_both_rest_bands(self):
        for p in (0, 1):
            for start in (12000, 16000):
                raw = arb_mat([[1, 2], [3, 4]])
                trans, V = signed_block(raw, p, start, [p, p + 2])
                self.assertEqual(trans, raw.transpose() * raw)
                self.assertTrue(V[0, 0] < 0 and V[1, 1] < 0)
                with patch("stage2.log_rows", return_value=raw), self.assertRaises(
                    ArithmeticError
                ):
                    signed_block(raw, p, start, [p, p + 2])

    def test_matrix_payment(self):
        Z = arb_mat(2, 64)
        Z[0, 0], Z[0, 1], Z[1, 0] = 1, 2, 1
        T, _, tau = metric(Z.transpose() * Z, arb(3), arb(2))
        self.assertTrue(T[0, 1].contains(1) and T[1, 1] < tau)
        with self.assertRaises(ArithmeticError):
            metric(Z.transpose() * Z, arb(3), arb(0))

    def test_joint_minimum(self):
        # Independent full inverse, with the last row paying its entire floor.
        V = arb_mat([[1, 2], [2, -1], [0, 0]])
        Z = arb_mat([[1, 2], [-3, 1], [1, 1]])
        C = arb_mat([[4, 0, 0], [0, 3, 0], [0, 0, 2]])
        direct = V.transpose() * (C + Z * Z.transpose() / 3).solve(V)
        top = arb_mat([[1, 2], [2, -1]])
        W = arb_mat([[1, 2], [-3, 1]])
        P = arb_mat([[4, 0], [0, 3]]).inv()
        T = arb_mat([[7, 1], [1, 7]]) / 2
        result = woodbury(
            top.transpose() * P * top, W.transpose() * P * top, W.transpose() * P * W, T
        )
        for a, b in zip(result.entries(), direct.entries(), strict=True):
            self.assertTrue(a.overlaps(b) and a.rad() < arb((1, -450)))


if __name__ == "__main__":
    unittest.main()
