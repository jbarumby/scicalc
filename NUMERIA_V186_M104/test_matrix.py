from test_m45 import dense
from higher import correction
from certify import J, b
from flint import acb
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
        actual = woodbury(
            V.transpose() * D.solve(V),
            Z.transpose() * D.solve(V),
            Z.transpose() * D.solve(Z),
            T,
        )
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

    def test_integrated_sextic(self):
        # Independent rational integral after s=b0*(1-y)/y. No divided differences.
        ctx.prec = 160
        n = 8
        a = arb(3) / 2
        q = [2 * (J + i) for i in range(n)]
        bs = [b(a, t) for t in q]
        P = arb_mat(n, n)
        P[0, 0] = a / arb((2 * q[0] - 1) * (2 * q[0] + 1)).sqrt()
        for i, t in enumerate(q[:-1]):
            P[i + 1, i] = a / arb((2 * t + 1) * (2 * t + 3)).sqrt()
            P[i + 1, i + 1] = a / arb((2 * t + 3) * (2 * t + 5)).sqrt()
        R = (P.transpose() * P) / bs[0]
        x = arb_mat(n, 1, [1, -3, 2, 1, -2, 4, -1, 2])
        M = dense(correction(a, 0, J, J + n, 6))

        def integrand(y, analytic):
            inv = [1 / (1 - (1 - v / bs[0]) * y) for v in bs]
            z = [inv[i] * x[i, 0] for i in range(n)]
            total = acb(0)
            for k in range(6):
                z = [inv[i] * sum(R[i, j] * z[j] for j in range(n)) for i in range(n)]
                total += y**k * sum(x[i, 0] * z[i] for i in range(n))
            return total / 2

        val = acb.integral(integrand, 0, 1)
        self.assertTrue(val.real.rad() < arb((1, -90)) and val.imag.contains(0))
        self.assertTrue(val.real.overlaps((x.transpose() * M * x)[0, 0]))

    def test_streamed_gram(self):
        import extended
        from resolvent import weighted_band

        n = 367
        U = [[arb(4)] * n, [arb(1)] * (n - 1)]
        V = arb_mat(n, 1, list(range(n)))
        Z = arb_mat(n + 2, 1, [i % 7 for i in range(n + 2)])
        W = arb_mat([[V[i, 0], Z[i + 2, 0]] for i in range(n)])
        original, _ = weighted_band(W, U)
        result, _ = extended.weighted_band(V, U, Z, 2)
        for x, y in zip(original.entries(), result.entries(), strict=True):
            self.assertTrue(x.overlaps(y) and y.rad() < arb((1, -900)))

    def test_extended_cost(self):
        import extended
        from unittest.mock import patch

        width, _ = inputs(SOURCE / "NUMERIA_V186S32/sources/v97-prepared.zip")
        a = ball(width)
        for p in (0, 1):
            with patch("extended.FAR", 6):
                Z = extended.columns(a, p, arb(5), QS + (4, 8, 9, 16), 6, 1000)
                self.assertEqual(Z.ncols(), 144)
                wide = extended.columns(a, p, arb(5), QS + (4, 8, 9, 16), 12, 640)
                self.assertEqual(wide.ncols(), 288)
            _, metric = extended.cost(a, p, arb(5), (2, 4), 1, 1000)
            self.assertTrue(metric[0, 0].contains(5))
            self.assertTrue(metric[0, 2].contains(-arb(2).log() / arb(2).sqrt()))

    def test_geometry(self):
        width, _ = inputs(SOURCE / "NUMERIA_V186S32/sources/v97-prepared.zip")
        from unittest.mock import patch

        with patch("localize.FAR", 6):
            for p in (0, 1):
                for side, den in [(4, 850), (4, 1000), (8, 2000)]:
                    self.assertEqual(
                        columns(ball(width), p, arb(5), QS, side, den).ncols(),
                        16 * side,
                    )


if __name__ == "__main__":
    unittest.main()
