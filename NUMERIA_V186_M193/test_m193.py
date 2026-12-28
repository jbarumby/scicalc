"""Independent small models, signs, thresholds and record tampering."""

from copy import deepcopy
from fractions import Fraction as Q
import unittest
from unittest.mock import patch
from flint import arb, arb_mat, ctx

import direct
import recovery as m
import window as w
import widthcap
from bridge193 import cholesky
from evidence import dyadic_proof, contacts
from produce import R1
from verify193 import HERE, load, verify_sector, verify_evidence, interval


class Algebra(unittest.TestCase):
    def setUp(self):
        ctx.prec = 768

    def test_gram_and_witness(self):
        z = arb_mat([[7, 1, 0], [1, 5, -1], [0, -1, 4]])
        self.assertEqual(direct.gram_test(z, arb(1), 2)["status"], "positive")
        a = arb_mat([[1, 3], [3, 4]])
        proof = direct.gram_test(a, arb(1) / 16, 1)
        self.assertEqual(proof["status"], "negative_minorant")
        v = arb_mat(2, 1, list(map(int, proof["vector"])))
        self.assertTrue((v.transpose() * a * v)[0, 0] < 0)
        with self.assertRaises(ArithmeticError):
            direct.gram_test(z, arb(0))

    def test_saddle(self):
        # One head, one low row, one high and one exterior.
        def one(x):
            return arb_mat([[x]])

        for sign in [-1, 1]:
            high = arb_mat([[2, -3, 1]])
            angular = arb_mat([[1, 4]])
            data = m.Payload(
                high.transpose() * high / 4,
                one(5),
                one(9),
                one(4),
                one(6 * sign),
                angular.transpose() * angular,
                one(-2),
                one(2),
                one(7),
                one(3),
                arb(8),
                arb(1) / 16,
                {},
            )
            with patch.object(direct, "H", 1), patch.multiple(
                m, H=1, J=1, S=2, LIFT=1, R=1
            ):
                y = arb(1) / 2
                N, _ = direct.direct_bound(one(11), data, y)
                old, _, _ = m.optimize(one(11), data, y, 1, 1)
                self.assertTrue(
                    all(a.overlaps(b) for a, b in zip(N.entries(), old.entries()))
                )
                bad = data._replace(K=one(-6 * sign))
                other, _ = direct.direct_bound(one(11), bad, y)
                self.assertFalse(N[0, 1].overlaps(other[0, 1]))

    def test_contacts(self):
        for tag, width in w.WIDTHS.items():
            powers = w.terms(width)
            self.assertEqual(powers, widthcap.support(width))
            self.assertEqual(powers.count((23, 23)), 1)
            self.assertEqual(powers.count((25, 5)), int(tag == "post25"))
            for bad in (powers[:-1], powers + powers[-1:], powers[:-1] + ((25, 25),)):
                with self.assertRaises(ArithmeticError):
                    widthcap.thresholds(width, bad, 128)
            for p in (0, 1):
                # Integrate all the first Legendre contacts by an independent formula.
                with w.geometry(tag), ctx.workprec(1152):
                    v = m.b.translation_rows(width, [p], p, 1)
                    a = m.ball(width)
                    total = arb(0)
                    for q, r in powers:
                        y = arb(q).log() / a
                        l = 2 - y
                        total += (
                            arb(r).log()
                            / arb(q).sqrt()
                            * (l if p == 0 else (l**3 - 3 * l * y * y) / 4)
                        )
                    self.assertTrue(v[0, 0].overlaps(total))
                l, h = interval(contacts(width, p)[1]["signed_head_entry"])
                if tag == "post25":
                    self.assertTrue(h < 0 if p == 0 else l > 0)
                else:
                    self.assertEqual((l, h), (0, 0))
        with self.assertRaises(ArithmeticError):
            w.terms(Q(2))

    def test_no_parameter_leak(self):
        initial = (m.S, m.R, m.LIFT, m.b.ENDS, w.spatial.ACTIVE_TERMS)
        with self.assertRaises(RuntimeError):
            with w.geometry("post25"):
                self.assertTrue(m.S == 768 and m.b.ENDS[-1] == 239)
                self.assertIn((25, 5), w.fast_rows.ACTIVE_TERMS)
                raise RuntimeError()
        self.assertEqual(initial, (m.S, m.R, m.LIFT, m.b.ENDS, w.spatial.ACTIVE_TERMS))

    def test_spatial_sweep(self):
        n = 16
        weights = list(range(1, n + 1))
        records = widthcap.thresholds(w.AFTER, w.terms(w.AFTER), n)

        def val(i):
            return weights[i] if 0 <= i < n else 0

        direct_rows = [
            max(
                sum(
                    c * val(i + d + int(j < k))
                    for j, (_, _, d, c) in enumerate(records)
                )
                for k in range(len(records) + 1)
            )
            for i in range(n)
        ]
        self.assertEqual(widthcap.maxima(weights, records), direct_rows)

    def test_recovered_powers(self):
        from powers import recovery

        # Independent column check from unnormalized primitive coefficients.
        from NUMERIA_V186S44.inverse_power import (
            inverse_power_entries,
            normalized_entry,
        )

        for p in (0, 1):
            W, c = recovery(w.BEFORE, p, 193, 224)
            self.assertTrue(0 < c < arb(1) / 10**6)
            boundary = inverse_power_entries(w.BEFORE, p, 204, 20, cut=204)
            for (n, l), value in boundary.items():
                i, j = n // 2 - 193, l // 2 - 193
                if j >= 0:
                    self.assertTrue(W[i, j].overlaps(normalized_entry(n, l, value)))
                    self.assertTrue(W[i, j].overlaps(W[j, i]))
            self.assertTrue(all(W[i, i] == 0 for i in range(11, 31)))
            self.assertTrue(all(W[i, i] > 0 for i in range(11)))
            with self.assertRaises(ArithmeticError):
                recovery(w.BEFORE, p, 193, 213)

    def test_historical_floor(self):
        for p in (0, 1):
            record = load((R1 / f"sector-{p}.json").read_bytes())
            dyadic_proof(record, p)
            record["M192R1"]["cases"][1]["diagnosis"]["refined_trial"]["trial"][
                "lo"
            ] = ["0", 0]
            with self.assertRaises(ArithmeticError):
                dyadic_proof(record, p)
        with self.assertRaises(ArithmeticError):
            cholesky(arb_mat([[1, 2], [2, 1]]))


class Records(unittest.TestCase):
    def test_sector(self):
        for tag in w.WIDTHS:
            for p in (0, 1):
                source = load((HERE / f"{tag}-{p}.json").read_bytes())
                verify_sector(source, tag, p)

                def reject(path, val):
                    r = deepcopy(source)
                    x = r
                    for t in path[:-1]:
                        x = x[t]
                    x[path[-1]] = val
                    with self.assertRaises(ValueError):
                        verify_sector(r, tag, p)

                reject(["RH_certified"], True)
                reject(["cut"], 194)
                reject(["parity"], 1 - p)
                for flag in ("S30_bridge", "full_1050", "L2_certified", "L3_certified"):
                    reject([flag], True)
                if tag != "S37":
                    reject(["refinement", "reserve", "dyadic", 1], -30)
                    reject(["refinement", "mixed_increment", "dyadic"], ["0", 0])
                    reject(["refinement", "limit"], 768)
                    reject(["baseline", "rayleigh", "hi"], ["1", 0])
                if tag == "post25" and p == 0:
                    reject(["first_refinement", "restriction", "start"], 2)
                    reject(
                        ["first_refinement", "refinement", "reserve", "dyadic", 1], -45
                    )
                    reject(["refinement", "previous_witness_rayleigh", "lo"], ["0", 0])
                reject(["active"], source["active"] + [[25, 5]])
                reject(["accounting", "ledger", 1, "lo"], 2999)
                reject(["accounting", "frequencies", "panels", 2, "start"], 171)
                reject(
                    ["accounting", "error", "dyadic", 1],
                    source["accounting"]["error"]["dyadic"][1] + 1,
                )
                if source["certificate"]["status"] == "positive":
                    reject(["certificate", "gram_error", "dyadic"], ["1", 0])
                    reject(["certificate", "blocks", 0, "start"], 1)
                else:
                    reject(["certificate", "rayleigh", "hi"], ["1", 0])

    def test_evidence(self):
        rec = load((HERE / "evidence.json").read_bytes())
        verify_evidence(rec)
        for key, bad in [
            ("J_plus_rank", 11),
            ("overlap_J3600", 5399),
            ("physical_schur_1050_floor", ["1", 0]),
            ("physical_schur_193_to_1049_floor", ["1", -29]),
            ("enriched_last_50_floor", ["1", -30]),
        ]:
            r = deepcopy(rec)
            r["geometry"]["sectors"][0][key] = bad
            with self.assertRaises(ValueError):
                verify_evidence(r)
        for path, bad in [
            (["embeddings", 1, "projection_leakage_squared", 1], ["1", 0]),
            (["pole_600", "sign"], -1),
            (["embeddings", 0, "pole", "residual", 0], ["0", 0]),
            (["physical_S32", "birman_schwinger_gap"], ["1", -376]),
        ]:
            r = deepcopy(rec)
            x = r["geometry"]["sectors"][0]
            for key in path[:-1]:
                x = x[key]
            x[path[-1]] = bad
            with self.assertRaises(ValueError):
                verify_evidence(r)
        with self.assertRaises(ValueError):
            load('{"errors":1,"errors":1}')


if __name__ == "__main__":
    unittest.main()
