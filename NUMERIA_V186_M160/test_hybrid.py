import json
import unittest
from fractions import Fraction
from pathlib import Path

from flint import arb, arb_mat, ctx
import certify
from checks import verify
from fast_rows import translation_rows
from head import canonical
from hybrid import signed_gram, check_cuts, woodbury, box_gram
from extended import weighted_band


class HybridTests(unittest.TestCase):
    def setUp(self):
        ctx.prec = 1152

    def overlap(self, A, B):
        self.assertEqual((A.nrows(), A.ncols()), (B.nrows(), B.ncols()))
        for a, b in zip(A.entries(), B.entries(), strict=True):
            self.assertTrue(a.overlaps(b) and a.rad() < arb((1, -850)))

    def test_two_independent_recurrences(self):
        width = Fraction(
            json.loads((certify.SOURCE / certify.HYBRID_SOURCE).read_bytes())[
                "width_exact"
            ]
        )
        for p in (0, 1):
            modes = list(range(p, 24, 2))
            ref = certify.translation_rows(width, modes, p, 64)
            for start in (0, 4, 31):
                self.overlap(
                    translation_rows(width, modes, p, 64, start),
                    certify.subset(ref, start, 64),
                )

    def test_signed_cross_and_parseval(self):
        for p in (0, 1):
            for lo in (600, 3600, 8000):
                raw = arb_mat([[1, 2], [2, 3]])
                A, V = signed_gram(arb_mat(raw), lo, p, [p, 2 + p])
                self.assertEqual(A, raw.transpose() * raw)
                for i in range(2):
                    n = 2 * (lo + i) + p
                    for j in range(2):
                        m = 2 * j + p
                        value = arb((2 * n + 1) * (2 * m + 1)).sqrt() / (
                            (n - m) * (n + m + 1)
                        )
                        self.assertTrue((V[i, j] + raw[i, j]).overlaps(value))

    def test_disjoint_partition(self):
        check_cuts([600, 3600, 8000])
        for cuts in ([600], [0, 600], [600, 8000, 8000], [600, 8000, 3600]):
            with self.assertRaises(ArithmeticError):
                check_cuts(cuts)

    def test_single_update_against_dense_inverse(self):
        # Two finite blocks and a third block paying lambda=2.
        V = arb_mat([[1, 2], [2, 3], [4, 1], [3, -2], [0, 0]])
        Z = arb_mat([[1, 0], [1, 1], [-1, 2], [1, 0], [3, 2]])
        metric = arb_mat([[3, 1], [1, 4]])
        D = arb_mat(
            [
                [4, 1, 0, 0, 0],
                [1, 4, 0, 0, 0],
                [0, 0, 5, 1, 0],
                [0, 0, 1, 5, 0],
                [0, 0, 0, 0, 2],
            ]
        )
        expected = V.transpose() * (D + Z * metric.inv() * Z.transpose()).solve(V)
        joint = arb_mat(4, 4)
        for i, d in ((0, 4), (2, 5)):
            gram, pivot = weighted_band(
                certify.subset(V, i, i + 2), [[arb(d)] * 2, [arb(1)]], Z, i
            )
            self.assertTrue(pivot > 0)
            joint += gram

        def part(r, c):
            return arb_mat([[joint[r + i, c + j] for j in range(2)] for i in range(2)])

        exterior = certify.subset(Z, 4, 5)
        T = metric + exterior.transpose() * exterior / 2
        result = woodbury(part(0, 0), part(2, 0), part(2, 2), T)
        self.overlap(result, expected)

    def test_blocked_box_gram(self):
        Z = arb_mat(8011, 2, [i % 5 for i in range(16022)])
        self.assertEqual(box_gram(Z), Z.transpose() * Z)

    def test_round_trip(self):
        A = arb_mat([[0, 1, arb(1) / 3, arb(-1, 1)]])
        B = canonical(A)
        self.assertTrue(
            all(b.contains(a) for a, b in zip(A.entries(), B.entries(), strict=True))
        )

    def test_bad_accounting(self):
        path = Path(__file__).with_name("sector-144-1.json")
        for mutation in ("duplicate", "gap", "charge", "global", "missing"):
            data = json.loads(path.read_bytes())
            a = data["accounting"]
            if mutation == "duplicate":
                a["ledger"].append(a["ledger"][0])
            elif mutation == "gap":
                a["ledger"][0]["hi"] -= 1
            elif mutation == "charge":
                a["payment"] = "1/2"
            elif mutation == "global":
                data["RH_certified"] = True
            else:
                data["trials"].pop()
            with self.assertRaises(ValueError):
                verify(data, 144, 1)


if __name__ == "__main__":
    unittest.main()
