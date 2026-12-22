import json, unittest
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch
from flint import arb, arb_mat, ctx
import m45, localize
from m53 import PINS, vector, endpoint
from test_m45 import dense
from certify import ACTIVE_TERMS, blocks_positive, inputs, SOURCE, ball


class LocalChecks(unittest.TestCase):
    def setUp(self):
        ctx.prec = 1024
        width, _ = inputs(SOURCE / "NUMERIA_V186S32/sources/v97-prepared.zip")
        self.a = ball(width)
        self.c = arb(47) / 10

    def test_clamping(self):
        for x in (-3, -1, 1, 3):
            result = localize.primitives(arb(x), 12)
            self.assertTrue(result[0].contains(2 if x < 0 else 0))
            self.assertTrue(all(v.contains(0) for v in result[1:]))

    def test_direct_box_integrals(self):
        # Integrate both reflected intervals separately in the original coordinate.
        a, c = self.a, self.c
        w = arb(1) / 1000
        shifts = [(arb(0), c)] + [
            (s * arb(q).log(), -arb(r).log() / arb(q).sqrt())
            for q, r in ACTIVE_TERMS
            for s in (-1, 1)
        ]

        def integ(n, x):
            u = x.min(a).max(-a) / a
            return a * [u, u * u / 2, (u**3 - u) / 2, (5 * u**4 - 6 * u**2) / 8][n]

        with patch.object(localize, "FAR", 2):
            for p in (0, 1):
                Z = localize.columns(a, p, c)
                for j in range(2):
                    n = 2 * j + p
                    for col in range(18):
                        q = [5, 7, 3][col // 6]
                        x = abs(arb(q).log() - a) + (col % 6 - 3) * w
                        y = x + w
                        val = arb(0)
                        for l, r, sg in [(x, y, 1), (-y, -x, (-1) ** p)]:
                            val += sg * sum(
                                t * (integ(n, r + s) - integ(n, l + s)) for s, t in shifts
                            )
                        val *= (arb(2 * n + 1) / (4 * w * a)).sqrt()
                        self.assertTrue(Z[j, col].overlaps(val))
                        self.assertTrue(Z[j, col].rad() < arb((1, -910)))

    def test_reject_overlaps(self):
        for qs in [(5, 5), (3, 9)]:
            with self.assertRaises(ArithmeticError):
                localize.columns(self.a, 0, self.c, qs=qs)

    def test_dense_woodbury(self):
        with patch.object(localize, "J", 1), patch.object(localize, "FAR", 5):
            U = [[arb(4)] * 4, [arb(1)] * 3]
            V = arb_mat([[1, 4], [3, -2], [0, 5], [2, 2]])
            Z = arb_mat([[1, 2], [3, -2], [3, 0], [1, 1], [0, 3]])
            g, base, _, k, t = localize.update(V, Z, arb(5), arb(2), U)
            self.assertGreater(k, 0)
            B = localize.subset(Z, 1, 5)
            ref = V.transpose() * (dense(U) + B * B.transpose() / t).solve(V)
            self.assertTrue(
                all(x.overlaps(y) for x, y in zip(g.entries(), ref.entries(), strict=True))
            )
            self.assertIsNotNone(blocks_positive(base - g, arb(0)))

    def test_far_split(self):
        # Minimize the two-variable scalar form and test the Schur boundary.
        c, f = self.c, arb("2.4")
        for r in [arb(0), arb(1), arb(3)]:
            t = c + 2 * r * r / f
            residual = 1 / c - (r / c) ** 2 / (r * r / c + f / 2)
            self.assertTrue(residual.overlaps(1 / t))

    def test_compression(self):
        # cI-A on three coordinates, with a pair of uncoupled coordinate probes.
        R = arb_mat([[4, 0, 1], [0, 4, -1], [1, -1, 4]])
        B = arb_mat([[1, 0], [0, 1], [0, 0]])
        Z = R * B
        self.assertEqual(
            R - Z * Z.transpose() / 4, arb_mat([[0, 0, 0], [0, 0, 0], [0, 0, arb(7) / 2]])
        )

    def test_source(self):
        raw = Path(m45.__file__).with_name("sector-0.json").read_bytes()
        self.assertEqual(sha256(raw).hexdigest(), PINS[0])
        rec = json.loads(raw)["cases"][-1]["next_failure"]
        self.assertEqual(vector(rec["dyadic_direction"]).nrows(), 53)
        self.assertTrue(endpoint(rec["rayleigh"]["Schur_minorant"]["hi"]) < 0)
        with self.assertRaises(ArithmeticError):
            vector([["1", -1]])

    def test_total_gram_both_reflections(self):
        a, c, w = self.a, self.c, arb(1) / 1000
        qs = [5, 7, 3, 11, 13, 2]
        for p in (0, 1):
            M = localize.total_gram(a, p, c, qs)
            # Combine sparse interval tests. Use the absolute-distance identity for
            # the overlap of two clipped intervals and include both mirror images.
            shifts = [(arb(0), c)] + [
                (sign * arb(q).log(), -arb(r).log() / arb(q).sqrt())
                for q, r in ACTIVE_TERMS
                for sign in (-1, 1)
            ]
            v = arb_mat(36, 1)
            pieces = []
            for i, q in enumerate(qs):
                factor = (i + 1) * (-1) ** i
                v[6 * i + i, 0] = factor
                x = abs(arb(q).log() - a) + (i - 3) * w
                for l, r, sg in [(x, x + w, 1), (-x - w, -x, (-1) ** p)]:
                    for s, t in shifts:
                        u = (l + s).max(-a).min(a)
                        b = (r + s).max(-a).min(a)
                        if b == u:
                            continue
                        pieces.append((u, b, t * sg * factor))
            total = arb(0)
            for l, r, t in pieces:
                for x, y, b in pieces:
                    total += t * b * (abs(l - y) + abs(r - x) - abs(l - x) - abs(r - y))
            qform = (v.transpose() * M * v)[0, 0]
            self.assertTrue(qform.overlaps(total / (4 * w)))
            self.assertTrue(qform.rad() < arb((1, -920)))
            self.assertIsNotNone(blocks_positive(M, c * c))
            self.assertIsNotNone(blocks_positive(-M, -2 * c * c))

    def test_reject_excess_exterior(self):
        with patch.object(localize, "J", 1), patch.object(localize, "FAR", 3):
            U = [[arb(4)] * 2, [arb(1)]]
            with self.assertRaises(ArithmeticError):
                localize.update(
                    arb_mat([[1], [1]]), arb_mat(3, 1), arb(1), arb(2), U, arb_mat([[3]])
                )
