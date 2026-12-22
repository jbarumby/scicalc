import unittest
from flint import arb, arb_mat, acb, ctx
from certify import b, band, blocks_positive, J, inputs, SOURCE
from resolvent import correction, tail, weighted_band
from m45 import prior, endpoint
from cap import improve


def dense(U):
    n = len(U[0])
    return arb_mat(
        n,
        n,
        [
            U[abs(i - j)][min(i, j)] if abs(i - j) < len(U) else 0
            for i in range(n)
            for j in range(n)
        ],
    )


class Checks(unittest.TestCase):
    def setUp(self):
        ctx.prec = 320
        self.a = arb(25) / 16

    def test_linear_matches_m31(self):
        for p in (0, 1):
            for j in (J, J + 2):
                args = self.a, p, arb("4.7"), arb(0), j, j + 15
                d, x, y = band(*args, True)
                f, U = tail(*args, 1)
                if j == J:
                    n = 2 * j + p
                    x[0] += self.a**2 / ((2 * n + 1) * (2 * n - 1) * 2 * b(self.a, n))
                self.assertTrue(
                    d == f and all(v.overlaps(w) for v, w in zip(x + y, U[0] + U[1], strict=True))
                )

    def test_integrated_quartic(self):
        # Independent rational integral after s=b0*(1-y)/y. No divided differences.
        ctx.prec = 160
        n = 6
        a = self.a
        q = [2 * (J + i) for i in range(n)]
        bs = [b(a, t) for t in q]
        P = arb_mat(n, n)
        P[0, 0] = a / arb((2 * q[0] - 1) * (2 * q[0] + 1)).sqrt()
        for i, t in enumerate(q[:-1]):
            P[i + 1, i] = a / arb((2 * t + 1) * (2 * t + 3)).sqrt()
            P[i + 1, i + 1] = a / arb((2 * t + 3) * (2 * t + 5)).sqrt()
        R = (P.transpose() * P) / bs[0]
        x = arb_mat(n, 1, [1, -3, 2, 1, -2, 4])
        M = dense(correction(a, 0, J, J + n, 4))

        def integrand(y, analytic):
            inv = [1 / (1 - (1 - v / bs[0]) * y) for v in bs]
            z = [inv[i] * x[i, 0] for i in range(n)]
            total = acb(0)
            for k in range(4):
                z = [inv[i] * sum(R[i, j] * z[j] for j in range(n)) for i in range(n)]
                total += y**k * sum(x[i, 0] * z[i] for i in range(n))
            return total / 2

        val = acb.integral(integrand, 0, 1)
        self.assertTrue(val.real.rad() < arb((1, -90)) and val.imag.contains(0))
        self.assertTrue(val.real.overlaps((x.transpose() * M * x)[0, 0]))

    def test_positive_increments(self):
        for p in (0, 1):
            prev = arb_mat(12, 12)
            for k in (1, 2, 3, 4):
                M = dense(correction(self.a, p, J, J + 12, k))
                self.assertIsNotNone(blocks_positive(M - prev, arb(0)))
                prev = M

    def test_banded_against_dense(self):
        for p in (0, 1):
            for k in (1, 2, 4):
                _, U = tail(self.a, p, arb("4.7"), arb(0), J, J + 20, k)
                V = arb_mat(20, 4, [arb(i * i - 70) / 31 for i in range(80)])
                A, r = weighted_band(V, U)
                B = V.transpose() * dense(U).solve(V)
                self.assertTrue(
                    r > 0
                    and all(x.overlaps(y) for x, y in zip(A.entries(), B.entries(), strict=True))
                )

    def test_prior_witnesses(self):
        ctx.prec = 1024
        for p in (0, 1):
            v, old, _ = prior(p)
            ray = old["rayleigh"]
            self.assertTrue(endpoint(ray["Schur_minorant"]["hi"]) < 0)
            self.assertTrue(endpoint(ray["physical_head"]["lo"]) > 0)
            self.assertEqual(v.nrows(), (45, 48)[p])

    def test_fail_closed(self):
        with self.assertRaises(ArithmeticError):
            weighted_band(arb_mat(2, 1), [[arb(1), arb(1)], [arb(2)]])
        with self.assertRaises(ArithmeticError):
            correction(self.a, 0, J - 1, J + 3, 2)
        with self.assertRaises(ArithmeticError):
            improve(1, [1, 2, 3], cells=7)

    def test_threshold_sum_against_direct_cells(self):
        from AUDIT_REPLAY_FULL.hybrid_tail import shared_threshold_rows, threshold_data

        ctx.prec = 896
        width, _ = inputs(SOURCE / "NUMERIA_V186S32/sources/v97-prepared.zip")
        n = 23
        w = [1 + (71 * i * i + 5 * i) % 19 for i in range(n)]
        records = threshold_data(width, n)
        observed = shared_threshold_rows(w, records)
        for i in range(n):
            values = []
            for k in range(27):
                total = 0
                for j, r in enumerate(records):
                    target = i + r["offset"] + int(j < k)
                    if 0 <= target < n:
                        total += r["coefficient"] * w[target]
                values.append(total)
            self.assertEqual(max(values), observed[i])

    def test_young_balance(self):
        # The move to a smaller nu also pays the larger residual multiplier.
        for exponent in (8, 32):
            nu = arb((1, -exponent))
            for a, b0 in ((3, 7), (1, nu), (2, -1)):
                x = (1 + nu) * a**2 + (1 + 1 / nu) * b0**2 - (a + b0) ** 2
                self.assertTrue(x.overlaps((nu * a - b0) ** 2 / nu))
