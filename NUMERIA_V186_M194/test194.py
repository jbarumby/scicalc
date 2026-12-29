"""Small independent Arb models and hostile changes to M194 records."""

from copy import deepcopy
from fractions import Fraction as Q
import unittest

from flint import arb, arb_mat, ctx

import cap27
import direct
import geometry194 as geo
import spatial
import strip194 as strip
import taylor194 as taylor
import verify194 as verify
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
        for tag in verify.PROFILES:
            for parity in (0, 1):
                with self.subTest(tag=tag, parity=parity):
                    self.check_sector(tag, parity)

    def check_sector(self, tag, p):
        def load(parity):
            return verify.read((verify.HERE / f"{tag}-{parity}.json").read_bytes())

        source = load(p)

        def check(record):
            verify.verify_sector(record, tag, p)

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
        reject(("active",), terms + [[27, 3]])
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

    def test_witness_scope(self):
        src = verify.read((verify.HERE / "logloss.json").read_bytes())

        def check(data):
            verify.verify_loss(data, verify.HERE)

        check(src)
        self.reject(src, check, ("coupled_gain_certified",), True)
        self.reject(src, check, ("isolated_log_only",), False)
        for parity in (0, 1):

            def reject(path, value):
                self.reject(src, check, ("sectors", parity, *path), value)

            reject(("source_sha256",), "0" * 64)
            reject(("physical_polynomial_lower", "dyadic"), ["0", 0])
            reject(("tests", 1, "k"), 160)
            reject(("tests", 0, "compressed", "denominator_bits"), 1)
            reject(("tests", 2, "compressed", "schur", "lo"), ["-1", 0])
            reject(("metric", "floor", "dyadic"), ["1", -175])

    def test_full_window_dependencies(self):
        from unittest.mock import patch

        complete = verify.summarize(verify.HERE)
        self.assertEqual(complete["largest_matrix_half_width"], "33/20")
        self.assertEqual(Q(complete["through_half_width"]), Q(33, 20) + Q(2) ** -587)
        self.assertEqual(
            complete["adjacent_extensions"][-1]["parity_files"],
            ["wide-0.json", "wide-1.json"],
        )
        self.assertTrue(all(complete[f] is False for f in verify.FLAGS))
        # Negative witnesses and their certified restrictions alone cannot
        # trigger an adjacent extension of the full window.
        with patch.object(verify, "PROFILES", ("162", "165", "lift")):
            partial = verify.summarize(verify.HERE)
            self.assertEqual(partial["largest_matrix_half_width"], "81/50")
            self.assertEqual(Q(partial["through_half_width"]), Q(81, 50) + Q(2) ** -551)

    def test_analysis(self):
        source = verify.read((verify.HERE / "analysis.json").read_bytes())
        verify.verify_analysis(source)

        def reject(path, value):
            self.reject(source, verify.verify_analysis, path, value)

        for flag in (*verify.FLAGS, "arbitrary_windows_certified"):
            reject((flag,), True)
        reject(("rectangles", "restricted_only"), False)
        reject(("rectangles", "global_growth_proved"), True)
        reject(("rectangles", "continuous", "panels"), 20597)
        reject(("finite_deficit", "finite_only"), False)
        reject(("semigroup", "half_width_extra_bits"), 102)
        reject(("semigroup", "uniform_hypothesis_proved"), True)
        reject(("semigroup", "b_low_upper"), ["1", 0])
        reject(("semigroup", "checked"), 52)
        reject(("adjacent_strip", "uniform_hypothesis_proved"), True)
        reject(("adjacent_strip", "implications", 1, "output_floor_bits"), 448)
        reject(("moments", "cases", 2, "s44_contour_valid"), True)
        reject(("moments", "cases", 3, "tail_upper"), ["1", -192])
        reject(("binet", "coefficients", 0), "1")
        reject(("binet", "moments", 33, "moment"), "0")
        contact = ("crossings", "165", 1)
        reject((*contact, "prime"), 27)
        reject((*contact, "even", "hi"), ["0", 0])
        reject((*contact, "odd", "lo"), ["0", 0])
        samples = source["rectangles"]["samples"]
        for tag, wrong in (("at27", "after27"), ("after27", "before27")):
            reject(
                ("rectangles", "samples", tag, "prime_27"), samples[wrong]["prime_27"]
            )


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
        for tag in ("165", "162"):
            with self.assertRaisesRegex(RuntimeError, "aborted"):
                with geo.setup(tag):
                    self.assertEqual(geo.m.S, verify.CASES[tag][2])
                    self.assertEqual(geo.b.ENDS[-1], verify.CASES[tag][6])
                    self.assertEqual((27, 3) in spatial.ACTIVE_TERMS, tag == "165")
                    raise RuntimeError("aborted")
            self.assertEqual(state(), initial)

        for variant, trial in verify.TRIALS.items():
            with self.assertRaises(ArithmeticError):
                with geo.setup("162", variant):
                    pass
            with geo.setup("165", variant):
                self.assertEqual((geo.m.R, geo.m.LIFT, geo.b.PROJECTION_BITS), trial)
                self.assertEqual(geo.b.STOP, geo.m.J + geo.m.R)
            self.assertEqual(state(), initial)

    def test_powers_and_spatial_sweep(self):
        n = 16
        weights = list(range(1, n + 1))

        def weight(i):
            return weights[i] if 0 <= i < n else 0

        for tag, width in geo.WIDTHS.items():
            powers = geo.active(width)
            self.assertEqual(powers, cap27.support(width))
            self.assertEqual(powers.count((25, 5)), 1)
            self.assertEqual(powers.count((27, 3)), int(tag == "165"))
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

    def test_exact_contact_and_rectangular_partition(self):
        with ctx.workprec(strip.BITS):
            length = arb(161) / 100
            stop = arb(169) / 100
            powers = strip.prime_powers(length + stop)
            self.assertEqual([q for q, _ in powers], [q for q, _ in verify.PRIMES])
            contact = arb(27).log() - length
            h = arb((1, -50))
            hit = strip.triangle(powers, length, contact + h)[1]
            self.assertTrue(
                hit > 0 and hit.overlaps(h * arb(3).log() / (length * arb(27).sqrt()))
            )
            self.assertEqual(strip.triangle(powers, length, contact - h)[1], 0)
            self.assertEqual(
                strip.triangle(powers, length, contact, exact_contact=True)[1], 0
            )
            with self.assertRaises(ArithmeticError):
                strip.triangle(powers, length, contact + h, exact_contact=True)
            base, pole, j0 = strip.diagonal(length, powers)
            result = strip.sweep(
                length, stop, powers, strip.series(length), base, pole, j0
            )
            knots = sum(
                length < u + sign * length < stop
                for _, (u, _) in powers
                for sign in (-1, 0, 1)
            )
            self.assertEqual(result["knots"], knots)
            self.assertGreaterEqual(result["panels"], knots + 1)
            for p in ("even", "odd"):
                self.assertGreater(verify.value(result[p + "_floor"]), Q(1, 64))

    def test_taylor_panels_and_independent_moments(self):
        old = (ctx.prec, ctx.cap)
        for width in (Q(1, 8), Q(1, 2), Q(2), Q(2) + Q(1, 2**100), Q(13)):
            last = Q(0)
            for left, right in taylor.panels(2 * width):
                self.assertEqual(left, last)
                self.assertLess(left, right)
                self.assertLessEqual(right, 2 * left if left else 1)
                last = right
            self.assertEqual(last, 2 * width)
            values, _ = taylor.moments(width, 3, bits=128)
            with ctx.workprec(320):
                independent = taylor.independent(width, 3, 256)
                for x, y in zip(values, independent, strict=True):
                    self.assertTrue(x.overlaps(y) and min(x, y) > 0)
                    self.assertTrue(max(x.rad(), y.rad()) < arb((1, -128)))
            self.assertEqual((ctx.prec, ctx.cap), old)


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
                powers = cap27.support(width)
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
                    for q, r in cap27.support(width)
                ]
                for p in (0, 1):
                    with self.subTest(tag=tag, parity=p):
                        modes = list(range(p, p + 16, 2))
                        gauss, info = spatial_gram(shifts, modes)
                        primitive, meta = spatial.spatial_gram(shifts, modes, 768)
                        self.assertEqual(info["pieces"], 31 if tag == "165" else 29)
                        self.assertEqual(meta["signed_shifts"], info["pieces"] - 1)
                        for a, b in zip(
                            gauss.entries(), primitive.entries(), strict=True
                        ):
                            self.check_pair(a, b)


if __name__ == "__main__":
    unittest.main()
