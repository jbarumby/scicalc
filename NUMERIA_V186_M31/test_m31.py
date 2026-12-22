import unittest
from certify import *
from NUMERIA_V186S43.structural import spatial_rows


class TestM31(unittest.TestCase):
    def setUp(self):
        ctx.prec = 896
        self.w = inputs(SOURCE / "NUMERIA_V186S32/sources/v97-prepared.zip")[0]

    def test_primitives(self):
        for q in (2, 7, 23):
            P = primitives(self.w, q, 12100)
            with ctx.workprec(1600):
                x = arb(q).log() / ball(self.w) - 1
                for n in (1, 600, 1200, 5999, 6000, 11999, 12100):
                    ref = (x.legendre_p(n - 1) - x.legendre_p(n + 1)) / (2 * n + 1)
                    self.assertTrue(ref.is_finite() and ref.overlaps(P[n]))

    def test_rows(self):
        for p in (0, 1):
            ms = list(range(p, 10, 2))
            old = spatial_rows(self.w, ACTIVE_TERMS, ms, p, 2 * 610 + p)[1]
            new = translation_rows(self.w, ms, p, 611)
            self.assertTrue(
                all(x.overlaps(y) for x, y in zip(old.entries(), new.entries(), strict=True))
            )

    def test_links(self):
        for p in (0, 1):
            args = ball(self.w), p, arb("4.71"), arb(0), 600, 610
            _, d, o = band(*args, True)
            _, base, _ = band(*args, False)
            M = arb_mat(10, 10)
            for i in range(10):
                M[i, i] = d[i]
                if i:
                    M[i, i - 1] = M[i - 1, i] = o[i - 1]
            Y = arb_mat(10, 3, [arb(i + 1) / 7 for i in range(30)])
            Z = weighted(Y, d, o)
            ref = Y.transpose() * M.solve(Y)
            self.assertTrue(
                all(x.overlaps(y) for x, y in zip(ref.entries(), Z.entries(), strict=True))
            )
            for i in range(10):
                M[i, i] -= base[i]
            self.assertIsNotNone(blocks_positive(M, arb(0)))

    def test_normalized_primitive(self):
        a = ball(self.w)
        for n in (1200, 1201, 6000, 12000):
            z = 2 * a * a / (2 * n + 1) * (arb(1) / (2 * n - 1) + arb(1) / (2 * n + 3))
            self.assertTrue(z.overlaps(b(a, n)))

    def test_rejections(self):
        with self.assertRaises(ArithmeticError):
            weighted(arb_mat([[1]]), [arb(-1)], [])
        with self.assertRaises(ArithmeticError):
            band(ball(self.w), 0, arb(5), arb(0), 600, 605, True)
        with self.assertRaises(ArithmeticError):
            primitives(self.w, 25, 30)
        self.assertIsNone(certified_floor(arb_mat([[1, 2], [2, 1]])))


if __name__ == "__main__":
    unittest.main()
