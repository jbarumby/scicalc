"""Small independent Arb models and hostile changes to M195 records."""

from copy import deepcopy
from fractions import Fraction as Q
import unittest

from flint import arb, arb_mat, ctx

import cap27, contact195, produce195
from unittest.mock import patch
from types import SimpleNamespace
import direct
import geometry195 as geo
import spatial
import records195 as verify
from certify import ball, components, moments, spatial_gram
from fast_rows import translation_rows
from NUMERIA_V186S37.physical_probes import (
    arch_low_pair,
    correlation_polynomial,
    normalization,
    polynomial,
)


class Records(unittest.TestCase):
    def reject(self, source, check, path, value):
        with self.subTest(field=path, replacement=value):
            record = deepcopy(source)
            obj = record
            for key in path[:-1]:
                obj = obj[key]
            obj[path[-1]] = value
            with self.assertRaises(ValueError):
                check(record)

    def test_json(self):
        for raw in (
            '{"status":0,"status":1}',
            '{"data":{"x":1,"x":1}}',
            "NaN",
            "Infinity",
        ):
            with self.assertRaises(ValueError):
                verify.read(raw)

    def test_sectors(self):
        for stem, (tag, p, profile) in verify.CASES.items():
            with self.subTest(stem=stem):
                self.check_sector(stem, tag, p, profile)

    def check_sector(self, stem, tag, p, profile):
        root = verify.HERE / "certificates"

        def load(parity):
            return verify.read((root / f"{stem[:-1]}{parity}.json").read_bytes())

        source = load(p)

        def check(record):
            verify.sector(record, tag, p, profile)

        def reject(path, value):
            self.reject(source, check, path, value)

        check(source)
        for flag in verify.FLAGS:
            reject((flag,), True)
        reject(("parity",), 1 - p)
        reject(("cut",), source["cut"] + 1)
        reject(("log_columns",), source["log_columns"] - 1)
        reject(("translations",), source["translations"] + 1)
        reject(("bits", 1), source["bits"][1] + 1)
        terms = source["active"]
        reject(("active",), terms[:-1])
        reject(("active",), terms + [[29, 29]])
        reject(("head", "quad", "pieces"), 2 * len(terms))
        reject(("head", "cap", "ordered_jumps", 0, 1), 0)
        reject(("boundary", "count"), 209)
        reject(("accounting", "spatial", "boundary_entries"), 211)
        for start in (2999, 3001):
            reject(("accounting", "ledger", 1, "lo"), start)
        reject(("accounting", "tail_pole"), load(1 - p)["accounting"]["tail_pole"])
        charges = ("accounting", "frequencies", "charges")
        reject((*charges, 0, "power"), 44)
        reject((*charges, 0, "coefficient"), "-1")
        reject((*charges, 12, "charge", "dyadic"), ["0", 0])
        for field in ("eps", "error", "tail_loss"):
            reject(("accounting", field, "dyadic"), ["0", 0])
        reject(("accounting", "reserve", "dyadic"), ["1", -29])
        reject(("refinement", "reserve", "dyadic"), ["1", -30])
        reject(("refinement", "mixed_increment", "dyadic"), ["0", 0])
        reject(("refinement", "limit"), source["bands"][0])
        reject(("proposal", "columns"), source["cut"])

        path = ("certificate",)
        c = source["certificate"]
        if c["status"] == "negative_minorant":
            i = c["index"]
            reject((*path, "vector", i), "0")
            reject((*path, "rayleigh", "hi"), ["1", 0])
            reject((*path, "physical_floor"), {"dyadic": ["1", -500]})
            reject(("restriction", "start"), i + 2)
            path = ("restriction", "certificate")
        else:
            reject(("restriction",), {"start": 0})
        reject((*path, "physical_floor", "dyadic"), ["1", 0])
        reject((*path, "gram_error"), {"dyadic": ["1", 0], "decimal_up": "1"})
        reject((*path, "blocks", 0, "start"), 1)
        reject((*path, "blocks", 1, "start"), 23)
        reject((*path, "blocks", 0, "count"), 0)

        reject(("probes", 1, "weight"), source["probes"][0]["weight"])
        reject(("probes", 1, "even"), source["probes"][0]["odd"])
        reject(("probes", 1, "odd"), source["probes"][0]["even"])
        reject(("accounting", "ledger"), source["accounting"]["ledger"] * 2)
        reject(("schur", "residual_debit_upper", "dyadic"), ["1", 0])
        reject(("schur", "complement_size"), source["bands"][0])
        reject(("schur", "ell", "dyadic"), ["1", -1])
        reject(("schur", "index"), source["schur"]["index"] + 1)
        reject(("attempts", 0, "bits"), 500)
        if source["status"] == verify.NEG:
            reject(("diagnostic", "physical_negative_inferred"), True)
            reject(
                ("diagnostic", "components", "high_bands"),
                source["diagnostic"]["components"]["head"],
            )
            reject(("diagnostic", "degree"), 999)
            reject(("diagnostic", "young_exponent"), -7)
            reject(("certificate", "vector", -1), str(int(c["vector"][-1]) + 1))
            r = verify.negative_report(source, stem)
            self.assertGreater(
                verify.value(r["polynomial_with_higher_modes_zero_floor"]), 0
            )
            self.assertLess(Q(r["young_fraction_upper"]), 1)

    def test_no_extension_from_restrictions(self):
        with patch.object(
            verify, "CASES", {k: v for k, v in verify.CASES.items() if v[2] == "base"}
        ):
            results, failures = verify.summarize(verify.HERE)
        self.assertEqual(len(failures["directions"]), 2)
        self.assertEqual(
            results["adjacent_extensions"],
            [
                dict(
                    half_width="42/25",
                    increment_bits=500,
                    output_floor_bits=485,
                    local_t_squared_from_total_width="161/50",
                )
            ],
        )
        self.assertFalse(results["windows"][1]["full_bilateral"])
        self.assertTrue(all(results[k] is False for k in verify.FLAGS))

    def test_full_sectors_and_adjacent_extension(self):
        results, failures = verify.summarize(verify.HERE)
        self.assertEqual(
            [r["common_floor_bits"] for r in results["windows"]], [484, 536]
        )
        self.assertEqual(
            [(r["file"], r["status"]) for r in failures["factorization_retries"]],
            [("expanded-0.json", "factorization_inconclusive")],
        )
        self.assertEqual(Q(results["through_half_width"]), Q(169, 100) + Q(2) ** -552)
        self.assertEqual(
            [r["output_floor_bits"] for r in results["adjacent_extensions"]], [485, 537]
        )
        self.assertTrue(
            all(
                r["first_certified_index"] == 0
                for r in results["sectors"]
                if r["floor_on_full_space"]
            )
        )
        self.assertEqual(sum(r["floor_on_full_space"] for r in results["sectors"]), 4)

    def test_analytic_scope(self):
        src = verify.read((verify.HERE / "certificates" / "analysis.json").read_bytes())
        verify.analytic(src)

        def reject(path, value):
            self.reject(src, verify.analytic, path, value)

        for flag in verify.FLAGS:
            reject((flag,), True)
        reject(("binet", "coefficients", 0), "0")
        reject(("binet", "moments", 33, "moment"), "0")
        reject(("sampling", "conditional_on_RH"), False)
        reject(("sampling", "pairs", "conditional_on_RH"), False)
        reject(("sampling", "pairs", "threshold", "hi"), ["2", 0])
        reject(("uniform", "weighted_uniform_proved"), True)
        reject(("uniform", "projection_condition_globally_refuted"), False)
        reject(("uniform", "increment_cost_upper"), ["1", 14])
        reject(
            ("uniform", "conditional_spectral_checks", 0, "small_t_ratio_upper"),
            ["1", 0],
        )
        reject(("arithmetic", "subexponential_bound_proved"), True)
        reject(("arithmetic", "finite_only"), False)
        reject(("arithmetic", "values", 11, "nodes"), 172566)
        reject(("arithmetic", "values", 0, "A"), src["arithmetic"]["values"][1]["A"])
        reject(("arithmetic", "prime_continuous_lower"), ["1", 0])
        reject(("bridge", "exceptional", "rank_upper"), 65)
        reject(("bridge", "V86_spectral_recomputed"), True)
        reject(("bridge", "trace_recomputed"), True)
        reject(("bridge", "missing_intermediate_dimension"), 0)
        reject(("bridge", "conditional_block_only"), False)
        reject(("bridge", "remote", "cut"), 3000)
        reject(("bridge", "quadrature", "omitted"), 0)
        reject(("bridge", "ordinary", "cells"), 1)


class Models(unittest.TestCase):
    def test_gram_and_negative_direction(self):
        with ctx.workprec(768):
            delta = arb(1) / 16
            good = arb_mat([[4, 1], [1, 3]])
            self.assertEqual(direct.gram_test(good, delta, 1)["status"], "positive")
            bad = arb_mat([[1, 3], [3, 4]])
            proof = direct.gram_test(bad, delta, 1)
            self.assertEqual(proof["status"], "negative_minorant")
            v = arb_mat(2, 1, list(map(int, proof["vector"])))
            rayleigh = (v.transpose() * bad * v)[0, 0] / (v.transpose() * v)[0, 0]
            lo, hi = verify.interval(proof["rayleigh"])
            self.assertTrue(hi < 0 and rayleigh.overlaps(ball(lo).union(ball(hi))))
            # Failure of a shifted pivot alone cannot certify a negative sign.
            with self.assertRaises(ArithmeticError):
                direct.gram_test(arb_mat([[delta]]), delta, 1)

    def test_scope_restored_on_exception(self):
        def state():
            return (
                ctx.prec,
                ctx.cap,
                geo.window.WIDTHS,
                geo.window.terms,
                direct.H,
                geo.m.S,
                geo.m.J,
                geo.m.R,
                geo.m.LIFT,
                geo.m.digamma,
                geo.b.HEAD_BITS,
                geo.b.PROJECTION_BITS,
                geo.b.ENDS,
                geo.certify.directional,
                geo.head.ACTIVE_TERMS,
                geo.fast_rows.ACTIVE_TERMS,
                spatial.ACTIVE_TERMS,
                geo.certify.ACTIVE_TERMS,
            )

        initial = state()
        for tag in ("169", "168"):
            with self.assertRaisesRegex(RuntimeError, "aborted"):
                with geo.setup(tag):
                    self.assertEqual(geo.m.S, verify.CONFIG[tag][1])
                    self.assertEqual(geo.b.ENDS[-1], verify.CONFIG[tag][2])
                    self.assertEqual((29, 29) in spatial.ACTIVE_TERMS, tag == "169")
                    raise RuntimeError("aborted")
            self.assertEqual(state(), initial)

        with self.assertRaises(ArithmeticError):
            with geo.setup("168", "expanded"):
                pass
        with geo.setup("169", "expanded"):
            self.assertEqual(
                (geo.m.R, geo.m.LIFT, geo.b.PROJECTION_BITS),
                verify.PROFILES["expanded"],
            )
            self.assertEqual(geo.b.STOP, geo.m.J + geo.m.R)
        self.assertEqual(state(), initial)

    def test_schur_residual_and_retry(self):
        with ctx.workprec(768):
            for i, c in [(0, 4), (1, 0)]:
                M = arb_mat(
                    [[c, 2], [2, 3]] if i == 0 else [[1, 7, 1], [7, c, 2], [1, 2, 3]]
                )
                result = produce195.schur(M, i, arb(1))
                exact = c - Q(4, 3)
                self.assertLessEqual(verify.down(result["sigma_lower"]), exact)
                self.assertGreaterEqual(verify.up(result["sigma_upper"]), exact)
                self.assertLess(
                    verify.up(result["sigma_upper"])
                    - verify.down(result["sigma_lower"]),
                    Q(2) ** -700,
                )
                with self.assertRaises(ArithmeticError):
                    produce195.schur(M, i, arb(0))
            result, attempts, delta = produce195.factor(
                arb_mat([[arb((1, -501))]]), 0, arb(1)
            )
            self.assertEqual(attempts[0]["status"], "factorization_inconclusive")
            self.assertEqual(delta, arb((1, -536)))
            self.assertEqual(result["status"], "positive")

    def test_independent_trial_functional(self):
        # Re-evaluate each cost as a scalar, with both off-diagonal signs.
        def mat(n):
            return arb_mat([[n]])

        zero = arb_mat(3, 3)
        data = SimpleNamespace(
            f=arb(7),
            joint=zero,
            L=arb_mat([[1, 1], [1, 3]]),
            err=arb(2),
            A=mat(4),
            K=mat(2),
            E=mat(3),
            C=mat(6),
            log=mat(5),
            Z=mat(2),
            V=mat(-3),
            W=mat(11),
        )
        with ctx.workprec(512), patch.object(produce195, "H", 1), patch.multiple(
            geo.m, LIFT=1, R=1, S=2
        ):
            N, _, B = produce195.reduced(mat(17), data)
            for x, u in [(1, 0), (0, 1), (2, -3)]:
                v = arb_mat([[x], [u]])
                t, w = (B * v).entries()
                y = ball(produce195.Y)
                cost = (1 + 1 / y) * (x * x + 2 * x * t + 3 * t * t) / 7 + (1 + y) * (
                    4 * x * x - 4 * w * x + 3 * w * w
                ) / 7
                q = (
                    17 * x * x
                    - 6 * u * x
                    + 11 * u * u
                    + 2 * u * (5 * t + 2 * w)
                    - 5 * t * t
                    - 6 * w * w
                    - 2 * x * x
                    - cost
                )
                self.assertTrue(q.overlaps(produce195.quad(N, v)))

    def test_powers_and_spatial_sweep(self):
        n = 16
        weights = list(range(1, n + 1))

        def weight(i):
            return weights[i] if 0 <= i < n else 0

        with patch.object(cap27, "support", contact195.support):
            self.sweep(n, weights, weight)

    def sweep(self, n, weights, weight):
        for tag, width in geo.WIDTHS.items():
            powers = geo.active(width)
            self.assertEqual(powers, cap27.support(width))
            self.assertEqual(powers.count((25, 5)), 1)
            self.assertEqual(powers.count((29, 29)), int(tag == "169"))
            for bad in (powers[:-1], powers + ((27, 3),), powers[:-1] + ((27, 27),)):
                with self.assertRaises(ArithmeticError):
                    cap27.thresholds(width, bad, n)
            jumps = cap27.thresholds(width, powers, n)
            # Enumerate every open cell between ordered jumps directly.
            rows = [
                max(
                    sum(
                        c * weight(i + d + (j < k))
                        for j, (_, _, d, c) in enumerate(jumps)
                    )
                    for k in range(len(jumps) + 1)
                )
                for i in range(n)
            ]
            self.assertEqual(cap27.maxima(weights, jumps), rows)


class PhysicalEntries(unittest.TestCase):
    def check_pair(self, a, b):
        for value in (a, b):
            self.assertTrue(value.is_finite() and value.rad() < arb((1, -105)))
        self.assertTrue(a.overlaps(b))

    def test_head_entries(self):
        for tag, width in geo.WIDTHS.items():
            with geo.setup(tag), ctx.workprec(1152):
                shifts = [
                    (arb(q).log() / ball(width), arb(r).log() / arb(q).sqrt())
                    for q, r in geo.active(width)
                ]
                powers = contact195.support(width)
                for p in (0, 1):
                    with self.subTest(tag=tag, parity=p):
                        modes = list(range(p, p + 10, 2))
                        common, _ = moments(width, 2 * modes[-1], reflected=True)
                        arch, ar, _ = components(width, modes, p, shifts, common)
                        rows = translation_rows(width, modes, p, len(modes))
                        for i, m in enumerate(modes):
                            for j, n in enumerate(modes):
                                # Integrate signed contacts directly in monomials.
                                coeff = list(map(ball, correlation_polynomial(m, n)))
                                entry = (
                                    2
                                    * normalization(m, n)
                                    * sum(
                                        arb(r).log()
                                        / arb(q).sqrt()
                                        * polynomial(coeff, arb(q).log() / ball(width))
                                        for q, r in powers
                                    )
                                )
                                self.check_pair(ar[i, j], entry)
                                self.check_pair(rows[i, j], entry)
                                if j <= i < 3:
                                    with ctx.workprec(192):
                                        direct_arch = arch_low_pair(width, m, n)
                                    self.check_pair(arch[i, j], direct_arch)

    def test_spatial_grams(self):
        for tag, width in geo.WIDTHS.items():
            with geo.setup(tag), ctx.workprec(1152):
                shifts = [
                    (arb(q).log() / ball(width), arb(r).log() / arb(q).sqrt())
                    for q, r in contact195.support(width)
                ]
                for p in (0, 1):
                    with self.subTest(tag=tag, parity=p):
                        modes = list(range(p, p + 16, 2))
                        gauss, info = spatial_gram(shifts, modes)
                        primitive, meta = spatial.spatial_gram(shifts, modes, 768)
                        self.assertEqual(info["pieces"], 33 if tag == "169" else 31)
                        self.assertEqual(meta["signed_shifts"], info["pieces"] - 1)
                        for a, b in zip(
                            gauss.entries(), primitive.entries(), strict=True
                        ):
                            self.check_pair(a, b)


if __name__ == "__main__":
    unittest.main()
