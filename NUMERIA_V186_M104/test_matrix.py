import unittest
from flint import arb, arb_mat, ctx
from matrix import absorption_matrix, woodbury, QS
from localize import columns
from certify import ball, inputs, SOURCE


class MatrixTests(unittest.TestCase):
    def setUp(self):
        ctx.prec = 1024

    def test_direct_inverse(self):
        D = arb_mat([[4, 1], [1, 3]])
        V = arb_mat([[1, 2], [3, 1]])
        Z = arb_mat([[1, 0], [2, 3]])
        T = absorption_matrix(arb_mat([[2, -1], [-1, 1]]), arb(3), arb(5))
        expected = V.transpose() * (D + Z * T.inv() * Z.transpose()).solve(V)
        actual = woodbury(V.transpose()*D.solve(V), Z.transpose()*D.solve(V),
                          Z.transpose()*D.solve(Z), T)
        for x, y in zip(actual.entries(), expected.entries(), strict=True):
            self.assertTrue(x.overlaps(y) and x.rad() < arb((1, -950)))

    def test_radius_debit(self):
        from refine import refined
        G = arb_mat(2, 2)
        good = arb_mat([[arb(2, "0.01"), 1], [1, 2]])
        bad = arb_mat([[arb(2, "1.9"), 1], [1, 2]])
        self.assertEqual(refined(good, G, arb(1), 2)["status"], "pass")
        self.assertEqual(refined(bad, G, arb(1), 2)["status"], "inconclusive")

    def test_invalid_penalty(self):
        I = arb_mat([[1]])
        with self.assertRaises(ArithmeticError):
            woodbury(I, I, I, -I)

    def test_geometry(self):
        width, _ = inputs(SOURCE / "NUMERIA_V186S32/sources/v97-prepared.zip")
        from unittest.mock import patch
        with patch("localize.FAR", 6):
            for p in (0, 1):
                self.assertEqual(columns(ball(width), p, arb(5), QS, 4).ncols(), 64)


if __name__ == "__main__":
    unittest.main()
