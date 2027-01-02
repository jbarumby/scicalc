"""Small independent Arb models and hostile changes to M196 records."""

from copy import deepcopy
from fractions import Fraction as Q
import unittest

from flint import arb, arb_mat, ctx

import cap27, contact196, produce195, produce196
import balance196, channel196, reserve196, obstruction196
from unittest.mock import patch
from types import SimpleNamespace
import direct
import geometry196 as geo
import spatial
import records196 as verify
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
            with self.assertRaises((ValueError, ArithmeticError)):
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
            return verify.read((root / f"{tag}-{parity}.json").read_bytes())

        source = verify.read((root / f"{stem}.json").read_bytes())

        def check(record):
            verify.sector(record, tag, p, profile)

        def reject(path, value):
            self.reject(source, check, path, value)

        check(source)
        for flag in verify.FLAGS:
            reject((flag,), True)
        reject(("parity",), 1 - p)
        reject(("cut",), source["cut"] + 1)
        reject(
            ("status",),
            "certified_positive" if source["status"] == verify.NEG else verify.NEG,
        )
        reject(("order",), 5)
        reject(("order_binet",), 19)
        reject(("reference_panel_end",), 302)
        reject(("head", "moments", "reflected"), False)
        reject(("head", "moments", "terms"), 5311)
        reject(("band_check", "initial_cut"), 1473)
        reject(("band_check", "selected"), source["band_check"]["previous"])
        reject(("bands", 0), source["bands"][0] + 1)
        reject(("bands", 2), source["bands"][2] - 1)
        reject(("young",), "1/256")
        reject(("log_columns",), source["log_columns"] - 1)
        reject(("translations",), source["translations"] + 1)
        reject(("bits", 1), source["bits"][1] + 1)
        terms = source["active"]
        reject(("active",), terms[:-1])
        reject(("active",), terms + [[31, 31]])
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
        reject(
            ("refinement", "reserve", "dyadic"),
            ["1", -49 if profile == "balanced" else -54],
        )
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

        reject(("probes", 2, "base"), 32)
        reject(("probes", 1, "q"), 29)
        reject(("probes", 1, "gap"), source["probes"][0]["gap"])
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
            reject(
                ("diagnostic", "components", "reserve_return"),
                source["diagnostic"]["components"]["mixed_increment"],
            )
            reject(
                ("diagnostic", "components", "mixed_increment"),
                source["diagnostic"]["components"]["mixed_debit"],
            )
            reject(("diagnostic", "young_exponent"), -7)
            reject(("certificate", "vector", -1), str(int(c["vector"][-1]) + 1))
            r = verify.negative_report(source, stem)
            self.assertGreater(
                verify.value(r["polynomial_with_higher_modes_zero_floor"]), 0
            )
            self.assertLess(Q(r["young_fraction_upper"]), 1)

    def test_s37_reserve_and_channel(self):
        root = verify.HERE / "certificates"
        for p in (0, 1):
            base = verify.read((root / f"reserve-{p}.json").read_bytes())
            ch = verify.read((root / f"channel-{p}.json").read_bytes())
            reserve196.verify(base, p)
            channel196.verify(ch, p, base)

            def reject_base(path, val):
                self.reject(base, lambda r: reserve196.verify(r, p), path, val)

            def reject_channel(path, val):
                self.reject(ch, lambda r: channel196.verify(r, p, base), path, val)

            for reject in (reject_base, reject_channel):
                for flag in verify.FLAGS:
                    reject((flag,), True)
                reject(("parity",), 1 - p)
                reject(("certificate", "physical_floor", "dyadic"), ["1", 0])
                reject(("certificate", "blocks", 0, "start"), 1)
            reject_base(("extra_reserve", "amount"), "1/8")
            reject_base(("extra_reserve", "start"), 599)
            reject_base(("extra_reserve", "returned_to"), [193, 601])
            reject_base(("extra_reserve", "exterior"), False)
            reject_base(("accounting", "ledger", 1, "lo"), 2999)
            reject_base(("accounting", "tail_loss_with_reserve", "dyadic"), ["1", -3])
            reject_base(("accounting", "ledger", 0, "floor", "dyadic"), ["1", -4])
            reject_channel(("head_weight",), "1/256")
            reject_channel(("bessel_checks",), 50)
            reject_channel(("band", 1), 4257)
            reject_channel(("reserve_sha256",), "0" * 64)
            reject_channel(("certificate",), base["certificate"])

    def test_balanced_witness(self):
        root = verify.HERE / "certificates"
        old = verify.read((root / "172-0.json").read_bytes())
        new = verify.read((root / "balanced-0.json").read_bytes())
        for key in ("head", "boundary", "accounting", "proposal", "bands", "bits"):
            self.assertEqual(old[key], new[key])
        self.assertEqual((old["status"], new["status"]), (verify.NEG, verify.YES))
        self.assertLess(verify.up(old["schur"]["sigma_upper"]), 0)
        self.assertGreater(verify.down(new["schur"]["sigma_lower"]), 0)
        test = balance196.tune(old)
        v = list(map(int, old["certificate"]["vector"]))
        norm = sum(t * t for t in v)
        mass = Q(sum(t * t for t in v[256:]), norm)
        self.assertEqual(mass, Q(test["low_squared_fraction"]))
        eps = sum(verify.up(old["accounting"][k]) for k in ("eps", "rho"))

        def cost(j):
            return 2 * mass * Q(2) ** -j + (1 - mass) * eps**2 * Q(2) ** j

        self.assertEqual(test["exponent"], 54)
        self.assertEqual(cost(49) - cost(54), Q(test["gain"]))
        a, b = verify.interval(old["certificate"]["rayleigh"])
        self.assertLess(b + cost(49) - cost(50), 0)
        self.assertGreater(a + cost(49) - cost(51), 0)
        self.assertLess(cost(54), min(cost(53), cost(55)))
        self.assertFalse(test["coupled_gain_inferred"])
        with self.assertRaises(ValueError):
            balance196.tune(new)

    def test_no_extension_from_restrictions(self):
        with patch.object(
            verify, "CASES", {k: v for k, v in verify.CASES.items() if v[2] == "base"}
        ):
            results, failures = verify.summarize(verify.HERE)
        self.assertEqual(len(failures["directions"]), 1)
        self.assertEqual(
            [
                (r["half_width"], r["increment_bits"], r["output_floor_bits"])
                for r in results["adjacent_extensions"]
            ],
            [("171/100", 551, 537)],
        )
        self.assertFalse(results["windows"][1]["full_bilateral"])
        self.assertTrue(all(results[k] is False for k in verify.FLAGS))
        with patch.object(verify, "CASES", {"172-0": ("172", 0, "base")}):
            results, _ = verify.summarize(verify.HERE)
        self.assertEqual(results["adjacent_extensions"], [])
        self.assertIsNone(results["through_half_width"])
        self.assertIsNone(results["largest_matrix_half_width"])

    def test_full_sectors_and_adjacent_extension(self):
        results, failures = verify.summarize(verify.HERE)
        self.assertEqual(
            [r["common_floor_bits"] for r in results["windows"]], [536, 536]
        )
        self.assertEqual(
            [(r["file"], r["status"]) for r in failures["factorization_retries"]],
            [],
        )
        self.assertEqual(Q(results["through_half_width"]), Q(43, 25) + Q(2) ** -551)
        self.assertEqual(
            [r["output_floor_bits"] for r in results["adjacent_extensions"]], [537, 537]
        )
        self.assertTrue(
            all(
                r["first_certified_index"] == 0
                for r in results["sectors"]
                if r["floor_on_full_space"]
            )
        )
        self.assertEqual(sum(r["floor_on_full_space"] for r in results["sectors"]), 4)
        self.assertEqual(
            [
                [(p["source"], p["floor_bits"]) for p in w["parities"]]
                for w in results["windows"]
            ],
            [
                [("171-0.json", 536), ("171-1.json", 524)],
                [("balanced-0.json", 536), ("172-1.json", 524)],
            ],
        )
        self.assertTrue(all(results[k] is failures[k] is False for k in verify.FLAGS))
        self.assertTrue(
            all(
                r["status"] == "analytic_premise_unproved" for r in failures["analytic"]
            )
        )
        self.assertEqual(len(failures["directions"]), 1)
        self.assertEqual(failures["directions"][0]["file"], "172-0.json")
        self.assertFalse(failures["directions"][0]["physical_negative_inferred"])
        for x in results["adjacent_extensions"]:
            # The loss is per unit of full width, twice the semilength step.
            self.assertLess(
                2 * x["lipschitz_total_width"] * Q(2) ** (-x["increment_bits"]),
                Q(2) ** (-x["output_floor_bits"]),
            )

    def test_analytic_scope(self):
        src = verify.read((verify.HERE / "certificates" / "analysis.json").read_bytes())
        verify.analytic(src)

        def reject(path, value):
            self.reject(src, verify.analytic, path, value)

        for flag in verify.FLAGS:
            reject((flag,), True)
        reject(("binet", "coefficients", 0), "0")
        reject(("binet", "moments", 33, "moment"), "0")
        reject(("weighted", "uniform_global_proved"), True)
        reject(("weighted", "weights_sha256"), "0" * 64)
        reject(("weighted", "cells"), 8191)
        reject(("weighted", "bound_floor_bits_at_most"), 601)
        reject(("weighted", "lipschitz"), 7799)
        reject(("weighted", "direct_regular_upper"), ["10", 0])
        reject(("weighted", "direct_at_850_upper"), ["9", 0])
        reject(("weighted", "width_loss_upper"), ["7800", 0])
        reject(("obstruction", "compressed_only"), False)
        reject(("obstruction", "assumes_RH"), True)
        geo = ("obstruction", "geometries", 2)
        reject((*geo, "active"), src["obstruction"]["geometries"][0]["active"])
        reject((*geo, "parities", 0, "size"), 350)
        reject((*geo, "combined", "mandl_debit"), {"lo": ["0", 0], "hi": ["0", 0]})
        reject(
            (*geo, "combined", "matrix", 0),
            src["obstruction"]["geometries"][0]["combined"]["matrix"][0],
        )
        reject(("arithmetic", "arithmetic_cutoff"), 14)
        reject(("arithmetic", "remote", "gap_included"), True)
        reject(("arithmetic", "xi", "sign_left"), src["arithmetic"]["xi"]["sign_right"])
        reject(("arithmetic", "strip_probes", 1, "active_panels", 1, -1), 29)
        reject(("arithmetic", "continuation", "full_window"), True)
        reject(("arithmetic", "subexponential_bound_proved"), True)
        reject(("arithmetic", "values", -1, "nodes"), 1106336)
        reject(("arithmetic", "values", 0, "A"), src["arithmetic"]["values"][1]["A"])
        reject(("bridge", "remote", "requires_S16_trace"), True)
        reject(("bridge", "remote", "parities", 1, "losses_upper", "last"), ["0", 0])
        reject(("bridge", "V86_spectral_recomputed"), True)
        reject(("bridge", "K400_reconstructed"), True)
        reject(("bridge", "trace_recomputed"), True)
        reject(("bridge", "missing_intermediate_dimension"), 0)
        reject(("bridge", "M96_from_M128", 0, "tail_start"), 599)
        reject(("bridge", "M96_from_M128", 1, "prefix_verified"), False)


class Models(unittest.TestCase):
    def test_douglas_weighted_congruence(self):
        # J = diag(d,1) [[1,1/2],[1,-1/2]] and M = 3 diag(d²,1).
        # The two columns have exact weighted Gram diag(2/3,1/6) for every d>0.
        with ctx.workprec(768):
            d = arb((1, -192))
            M = arb_mat([[3 * d * d, 0], [0, 3]])
            J = arb_mat([[d, d / 2], [1, -arb(1) / 2]])
            S = arb_mat([[2 / d, 1 / d], [0, 2]])
            T = S.transpose() * M * S
            h = arb((1, -800))
            for A, C, ell in ((M, J, d * d), (T, S.transpose() * J, arb(4))):
                obstruction196.floor_proof(A, ell, ell / 4)
                response, H, debit, _ = obstruction196.response(A, C, h, ell)
                a, b = verify.interval(response["resolvent_over_h"])
                self.assertLessEqual(a, Q(2, 3))
                self.assertLessEqual(Q(2, 3), b)
                self.assertLess(b - a, Q(2) ** -100)
                self.assertTrue(debit > 0 and H[0, 1].contains(0))
            # Transforming just the metric changes the quantity under test.
            wrong, *_ = obstruction196.response(T, J, h, arb(4))
            self.assertLess(verify.interval(wrong["resolvent_over_h"])[1], Q(1, 5))
            with self.assertRaises(ArithmeticError):
                obstruction196.floor_proof(M, arb(1), arb(1) / 4)

    def test_double_eigenvalue(self):
        with ctx.workprec(768):
            M = arb_mat([[3, 0], [0, 3]])
            J = arb_mat([[1, 1], [1, -1]])
            r, *_ = obstruction196.response(M, J, arb((1, -800)), arb(1))
            l, u = verify.interval(r["resolvent_over_h"])
            self.assertLessEqual(l, Q(2, 3))
            self.assertLessEqual(Q(2, 3), u)
            self.assertLess(u - l, Q(2) ** -100)

    def test_harmonic_contact_guard(self):
        with ctx.workprec(512):
            L = arb(31).log()
            h = arb((1, -96))
            # A strip cut by a contact requires a fresh subdivision.
            with self.assertRaises(ArithmeticError):
                obstruction196.terms(L - h / 2, h)
            old = obstruction196.terms(L - 2 * h, h)
            new = obstruction196.terms(L + h, h)
            self.assertEqual(old[-1][:2], (29, 29))
            self.assertEqual(new[-1][:2], (31, 31))
            self.assertTrue((new[-1][3] * arb(31).sqrt()).overlaps(L))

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
        for tag in ("172", "171"):
            with self.assertRaisesRegex(RuntimeError, "aborted"):
                with geo.setup(tag):
                    self.assertEqual(geo.m.S, verify.CONFIG[tag][1])
                    self.assertEqual(geo.b.ENDS[-1], verify.CONFIG[tag][2])
                    self.assertEqual((31, 31) in spatial.ACTIVE_TERMS, tag == "172")
                    raise RuntimeError("aborted")
            self.assertEqual(state(), initial)

        with self.assertRaises(ArithmeticError):
            with geo.setup("171", "unrecognized"):
                pass
        with geo.setup("172", "balanced"):
            self.assertEqual(
                (geo.m.R, geo.m.LIFT, geo.b.PROJECTION_BITS),
                verify.PROFILES["balanced"],
            )
            self.assertEqual(geo.b.STOP, geo.m.J + geo.m.R)
        self.assertEqual(state(), initial)

    def test_schur_residual_and_retry(self):
        with ctx.workprec(768):
            for i, c in [(0, 4), (1, 0)]:
                M = arb_mat(
                    [[c, 2], [2, 3]] if i == 0 else [[1, 7, 1], [7, c, 2], [1, 2, 3]]
                )
                result = produce196.schur(M, i, arb(1))
                exact = c - Q(4, 3)
                self.assertLessEqual(verify.down(result["sigma_lower"]), exact)
                self.assertGreaterEqual(verify.up(result["sigma_upper"]), exact)
                self.assertLess(
                    verify.up(result["sigma_upper"])
                    - verify.down(result["sigma_lower"]),
                    Q(2) ** -700,
                )
                with self.assertRaises(ArithmeticError):
                    produce196.schur(M, i, arb(0))
            result, attempts, delta = produce196.factor(
                arb_mat([[arb((1, -545))]]), 0, arb(1)
            )
            self.assertEqual(attempts[0]["status"], "factorization_inconclusive")
            self.assertEqual(delta, arb((1, -552)))
            self.assertEqual(result["status"], "positive")

    def test_exhaustion_is_not_a_sign(self):
        with self.assertRaises(produce196.FactorizationInconclusive) as err:
            produce196.factor(arb_mat([[0]]), 0, arb(1))
        record = produce196.failure(err.exception)
        self.assertEqual(record["status"], "factorization_inconclusive")
        self.assertEqual([r["bits"] for r in record["attempts"]], [536, 552, 584])
        self.assertEqual(
            produce196.failure(ValueError("corrupt"))["status"], "computational_error"
        )
        self.assertEqual(
            produce196.failure(ArithmeticError("Schur residual inconclusive"))[
                "status"
            ],
            "factorization_inconclusive",
        )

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

        with patch.object(cap27, "support", contact196.support):
            self.sweep(n, weights, weight)

    def sweep(self, n, weights, weight):
        for tag, width in geo.WIDTHS.items():
            powers = geo.active(width)
            self.assertEqual(powers, cap27.support(width))
            self.assertEqual(powers.count((25, 5)), 1)
            self.assertEqual(powers.count((29, 29)), 1)
            self.assertEqual(powers.count((31, 31)), int(tag == "172"))
            self.assertNotIn((32, 2), powers)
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
                powers = contact196.support(width)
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
                    for q, r in contact196.support(width)
                ]
                for p in (0, 1):
                    with self.subTest(tag=tag, parity=p):
                        modes = list(range(p, p + 16, 2))
                        gauss, info = spatial_gram(shifts, modes)
                        primitive, meta = spatial.spatial_gram(shifts, modes, 768)
                        self.assertEqual(info["pieces"], 35 if tag == "172" else 33)
                        self.assertEqual(meta["signed_shifts"], info["pieces"] - 1)
                        for a, b in zip(
                            gauss.entries(), primitive.entries(), strict=True
                        ):
                            self.check_pair(a, b)


if __name__ == "__main__":
    unittest.main()
