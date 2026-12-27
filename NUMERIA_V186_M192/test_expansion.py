"""Small independent integrations, dense Schur complements and scope checks."""

from fractions import Fraction
import json
import unittest

from flint import arb, arb_mat, ctx

import bridge as b
from spatial import projection, spatial_gram


def gram(X):
    return X.transpose() * X


class ExpansionTest(unittest.TestCase):
    def setUp(self):
        ctx.prec = 1152
        ref = b.certify.SOURCE / b.certify.HYBRID_SOURCE
        self.w = Fraction(json.loads(ref.read_bytes())["width_exact"])

    def agree(self, A, B):
        b.agree(A, B)
        self.assertTrue(all(x.rad() < arb((1, -900)) for x in A.entries()))

    def test_spatial_integrals(self):
        a = b.ball(self.w)
        shifts = [
            (arb(q).log() / a, arb(s).log() / arb(q).sqrt())
            for q, s in b.certify.ACTIVE_TERMS
        ]
        for p in (0, 1):
            modes = list(range(p, 24, 2))
            total, _ = spatial_gram(shifts, modes, 1024)
            independent, _ = b.certify.spatial_gram(shifts, modes)
            self.agree(total, independent)
            cols = projection(self.w, p, 4, 12, 55, 1024)
            direct = b.certify.translation_rows(self.w, modes, p, 55)
            self.agree(cols, b.block(direct, 0, 4, 55, 8))

    def test_signed_low_coupling(self):
        # A single sign error would turn an indefinite Schur matrix positive.
        one = arb_mat([[1]])
        zero = arb_mat([[0]])
        data = b.Data(
            arb_mat([[1, 1], [1, 1]]),
            one,
            zero,
            zero,
            zero,
            zero,
            arb(1),
            -one,
            one,
            one,
            [],
            {},
        )
        result, _ = b.condense(one, data, arb(1), arb(0))
        self.agree(result, arb_mat([[1, -3], [-3, 3]]) / 2)
        self.assertTrue(result.det() < 0)

    def test_dense_inverse_with_exterior(self):
        # Two low coordinates, two finite bands, two exterior rows.
        Z = arb_mat([[1, 1], [-1, 1], [1, 0], [1, 3], [3, 1], [-1, 1], [1, 2], [2, -1]])
        V = arb_mat(
            [[1, 2], [1, -3], [1, 3], [2, 1], [0, 1], [2, 4], [-2, -3], [1, -1]]
        )
        C = arb_mat([[5, 1], [1, 3]])
        W = arb_mat([[4, 1, 0, 0], [1, 4, 0, 0], [0, 0, 3, 1], [0, 0, 1, 5]])
        P = -b.subset(V, 6, 8)
        Zt = b.subset(Z, 6, 8)
        U = arb_mat(
            4, 4, [x for i in range(2, 6) for x in (V[i, 0], V[i, 1], Z[i, 0], Z[i, 1])]
        )
        joint = U.transpose() * W.solve(U)
        y = arb(1) / 64
        head = arb_mat([[7, 2], [2, 9]])
        low = arb_mat([[-1, 2], [2, 3]])
        data = b.Data(
            joint,
            C,
            gram(P),
            gram(Zt),
            Zt.transpose() * P,
            arb_mat(2, 2),
            arb(5),
            b.subset(V, 0, 2),
            b.subset(Z, 0, 2),
            low,
            [],
            {},
        )
        # Exact comparison uses a zero logarithmic exterior with the same Young factor.
        D = arb_mat(8, 8)
        for i in range(2):
            for j in range(2):
                D[i, j] = low[i, j]
        for i in range(4):
            for j in range(4):
                D[i + 2, j + 2] = W[i, j]
        D[6, 6] = D[7, 7] = 5 / (1 + y)
        physical = b.stack(head, V, D + Z * C.solve(Z.transpose()))
        B = b.block(physical, 4, 0, 6, 4)
        expected = b.prefix(physical, 4) - B.transpose() * b.block(
            physical, 4, 4, 6, 6
        ).solve(B)
        result, _ = b.condense(head, data, y, arb(0))
        self.agree(result, expected)

    def test_boundary_by_single_primitives(self):
        from NUMERIA_V186S41.high_arch import expansion

        coeff, _ = expansion(20)
        for p in (0, 1):
            V = arb_mat(20, b.H)
            self.assertEqual(b.correct_boundary(V, self.w, p), 210)
            # Integrate one step at a time, without a projection at the cut.
            for i in range(20):
                n = 2 * (b.BASE + i) + p
                state = {n: Fraction(1)}
                results = {}
                for k in range(1, 41):
                    nxt = {}
                    for m, t in state.items():
                        for l, d in ((m - 1, -1), (m + 1, 1)):
                            nxt[l] = nxt.get(l, 0) + d * t / (2 * m + 1)
                    state = nxt
                    if k % 2 == 0:
                        factor = coeff[k // 2 - 1] * (-1) ** (k // 2) * self.w**k
                        for m, t in state.items():
                            if m // 2 < b.H:
                                results[m] = results.get(m, 0) + t * factor
                for col in range(b.H):
                    m = 2 * col + p
                    expected = (
                        b.ball(results.get(m, Fraction(0)))
                        * (arb(2 * n + 1) / (2 * m + 1)).sqrt()
                    )
                    self.assertTrue(V[i, col].overlaps(expected))
                    self.assertTrue(V[i, col].rad() < arb((1, -1050)))

    def test_cut_and_restore(self):
        original = (
            b.higher.J,
            b.certify.J,
            b.head.H,
            ctx.prec,
        )
        with b.configured():
            self.assertEqual((b.higher.J, b.certify.J, b.head.H), (b.BASE, b.BASE, 192))
            for p in (0, 1):
                b.domain(self.w, p)
                eps, _ = b.digamma(self.w, p, b.BASE, 20, b.ENDS)
                self.assertTrue(0 < eps**2 / b.reserve() < arb("1e-114"))
            b.higher.J += 1
            with self.assertRaises(ArithmeticError):
                b.domain(self.w, 0)
        self.assertEqual(
            original,
            (
                b.higher.J,
                b.certify.J,
                b.head.H,
                ctx.prec,
            ),
        )

    def test_frequency_partition(self):
        for p in (0, 1):
            single, _ = b.digamma(self.w, p, 600, 20, (500,))
            original = b.certify.digamma_residue(self.w, p, 600, 20)
            self.assertTrue(abs(single - original) < arb((1, -1020)))
            split, _ = b.digamma(self.w, p, b.BASE, 20, b.ENDS)
            coarse, _ = b.digamma(self.w, p, b.BASE, 20, (b.ENDS[0],))
            self.assertTrue(0 < split < coarse)
            for ends in ((120, 120), (125, 110), (120, 300)):
                with self.assertRaises(ArithmeticError):
                    b.digamma(self.w, p, b.BASE, 20, ends)

    def test_restriction(self):
        n = b.H + b.SPLIT - b.BASE
        A = arb_mat(n, n)
        for i in range(n):
            A[i, i] = i + 1
        sub = b.restrict(A, 176, 536)
        self.assertEqual(sub.nrows(), 176 + 64)
        self.assertEqual(sub[175, 175], 176)
        self.assertEqual(sub[176, 176], b.H + 536 - b.BASE + 1)
        self.assertEqual(sub[239, 239], n)
        for h, j in [(193, 600), (176, 601), (192, b.BASE - 1)]:
            with self.assertRaises(ArithmeticError):
                b.restrict(A, h, j)


if __name__ == "__main__":
    unittest.main()
