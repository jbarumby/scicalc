"""Rational checks on outward endpoints. The Arb reconstruction is separate."""

from pathlib import Path
from fractions import Fraction as Q
import re, sys

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "NUMERIA_V186_M195"
sys.path.insert(0, str(PRIOR))
from records195 import (
    check,
    read,
    encode,
    interval,
    up,
    down,
    value,
    PRIMES,
    FUZZ,
    positive,
    verify_primitive,
    FLAGS,
    YES,
    NEG,
    hash_bytes,
    deficit,
    scalar,
    dyadic,
)
import balance196, arithmetic196, obstruction196, reserve196, channel196

BASE = "59fe94461f573812e71e1f237cc3e20348d4f46b"
CONFIG = {
    "171": (
        Q(171, 100),
        1728,
        299,
        "c1c17bea41fe8f48dc6fbd918a77ca0400628fa9c8dc0f7a3ed28d38d9b1870f",
    ),
    "172": (
        Q(43, 25),
        1856,
        297,
        "42550baf12768c6587ea534e6505f4a52dd48e8355e6b803d3c3ff63c5845ccc",
    ),
}
PROFILES = dict.fromkeys(("base", "balanced"), (2048, 512, 6656))
CASES = {f"{tag}-{p}": (tag, p, "base") for tag in CONFIG for p in (0, 1)}
CASES["balanced-0"] = ("172", 0, "balanced")
BRIDGE = {f"reserve-{p}": p for p in range(2)}


def common(d):
    check(d["base_commit"] == BASE and d["stage"] == "M196", "source")
    check(all(d[key] is False for key in FLAGS), "global implication")


def probes(rows, tag, a):
    check(
        [(r["q"], r["base"]) for r in rows] == [(29, 29), (31, 31), (32, 2)], "probes"
    )
    for row in rows:
        x, y = interval(row["threshold"])
        lo, hi = interval(row["gap"])
        l, h = interval(row["weight"])
        check(0 < l <= h and max(2 * (a - y), lo) <= min(hi, 2 * (a - x)), "threshold")
        if row["q"] == 31:
            check(
                Q("1.716993602242572") < x < y < Q("1.716993602242574")
                and Q(".61676230901763") < l < h < Q(".61676230901764")
                and max(31 * l * l, 4 * x * x) <= min(31 * h * h, 4 * y * y),
                "weight of 31",
            )
        el, eh = interval(row["even"])
        ol, oh = interval(row["odd"])
        enabled = row["q"] == 29 or (tag == "172" and row["q"] == 31)
        if enabled:
            check(
                lo > 0 and eh < 0 < ol and max(-h * hi / a, el) <= min(-l * lo / a, eh),
                "active contact",
            )
            check(
                max(ol, l * lo * (12 * x * x - hi * hi) / (4 * a**3))
                <= min(oh, h * hi * (12 * y * y - lo * lo) / (4 * a**3)),
                "odd sign",
            )
        else:
            check(hi < 0 and el == eh == ol == oh == 0, "inactive contact")


def sector(r, tag, p, profile="base"):
    common(r)
    a, n, end, pin = CONFIG[tag]
    u, k, projection = PROFILES[profile]
    h, bits = 256, 3136
    check(
        r["tag"] == tag
        and r["parity"] == p
        and type(r["parity"]) is int
        and r["profile"] == profile
        and (profile == "base" or (tag, p) == ("172", 0)),
        "sector",
    )
    head = r["head"]
    terms = PRIMES + [[29, 29]] + ([[31, 31]] if tag == "172" else [])
    probes(r["probes"], tag, a)
    check(hash_bytes(encode(head["cap"])) == pin, "integer Schur sweep")
    calibration = r["band_check"]
    check(
        (
            calibration["initial_cut"],
            calibration["initial_panel"],
            calibration["panel_end"],
        )
        == (1472, 302, end)
        and interval(calibration["initial"])[1] < 0
        and interval(calibration["previous"])[1]
        < Q(calibration["target"])
        == Q(3, 25)
        < interval(calibration["selected"])[0]
        and end * a < 512 < (end + 1) * a <= 302 * a
        and 3 * a / 2 < Q(31, 10),
        "band eligibility",
    )
    check(
        head["moments"]["reflected"] is True and head["moments"]["terms"] == 5312,
        "moments",
    )
    check(
        r["active"] == terms
        and Q(head["width"]) == a
        and head["p"] == p
        and head["bits"] == bits,
        "support",
    )
    check(
        r["cut"] == h
        and head["quad"]
        == dict(
            polynomial_degree=4 * (h - 1) + 2 * p,
            exact_Gauss_Legendre_order=2 * h - 1 + p,
            pieces=2 * len(terms) + 1,
        ),
        "head and partition",
    )
    cap = head["cap"]
    check(
        cap["cells"] == 262144
        and cap["coefficient_scale"] == 2**48
        and 0 < cap["minimum_weight"] <= 2**40
        and sorted((q, s) for q, s, _, _ in cap["ordered_jumps"])
        == sorted((q, s) for q, _ in terms for s in (-1, 1)),
        "spatial cap",
    )
    check(
        r["bands"] == [n, 3000, 6000]
        and r["bits"] == [bits, projection, 1536, 768, 2560, 1536]
        and (r["translations"], r["log_columns"], r["reference_panel_end"])
        == (u, k, end)
        and (r["young"], r["order"], r["order_binet"], r["angular_rank"])
        == ("1/128", 6, 20, 20),
        "parameters",
    )
    g = r["accounting"]
    y = g["spatial"]
    b = r["boundary"]
    check(
        y["signed_shifts"] == 2 * len(terms)
        and y["polynomial_degree"] == 4 * (h + u - 1) + 2 * p
        and (b["head"], b["cut"], b["parity"], b["count"]) == (h, h, p, 210)
        and y["boundary_entries"] == 210,
        "crossing",
    )
    cuts = g["ledger"]
    check(
        [(x["lo"], x["hi"]) for x in cuts] == [(n, 3000), (3000, 6000)],
        "gap or duplicate debit",
    )
    check(
        all(down(x["pivot"]) > 0 for x in cuts)
        and 0
        < down(cuts[0]["floor"])
        < down(cuts[1]["floor"])
        < down(g["exterior_floor"]),
        "band pivots",
    )
    eps = up(g["eps"])
    exact = verify_primitive(g["frequencies"], a, 2 * h + p)
    check(
        exact / FUZZ <= eps <= exact * FUZZ and eps * 10**12 < up(g["legacy_eps"]),
        "primitive total",
    )
    s = down(g["reserve"])
    d = (eps + up(g["rho"])) ** 2
    check(
        s == Q(2) ** -30
        and 0 < d <= s * up(g["error"]) <= d * FUZZ
        and eps < up(g["tail_loss"]) < Q(1, 10**6),
        "mixed debit",
    )
    check(up(g["tail_pole"]) == 0 if p == 0 else up(g["tail_pole"]) > 0, "pole")
    x = r["refinement"]
    t = down(x["reserve"])
    check(
        (x["first"], x["limit"], x["support_end"], x["order"]) == (h, n - 20, n, 20)
        and t == Q(2) ** (-54 if profile == "balanced" else -49),
        "refinement",
    )
    diff = d * (1 / t - 1 / s)
    check(diff <= up(x["mixed_increment"]) <= diff * FUZZ, "mixed increment")
    l, z = interval(x["uniform_power_bound"])
    check(0 < l and l + eps <= up(g["tail_loss"]) <= (z + eps) * FUZZ, "power budget")
    trial = r["proposal"]
    check(
        (trial["rows"], trial["columns"]) == (u + k, n)
        and re.fullmatch("[0-9a-f]{64}", trial["digest"]),
        "trial",
    )
    c = r["certificate"]
    tries = r["attempts"]
    check(
        1 <= len(tries) <= 3
        and tries[-1]["status"] == c["status"]
        and all(t["status"] == "factorization_inconclusive" for t in tries[:-1])
        and [(t["bits"], t["precision"]) for t in tries]
        == [(s - 12 * p, prec) for s, prec in [(536, 1536), (552, 1792), (584, 2048)]][
            : len(tries)
        ],
        "shift policy",
    )
    delta = Q(2) ** -tries[-1]["bits"]
    check(
        r["status"] == (YES if c["status"] == "positive" else NEG),
        "result classification",
    )
    i = 0
    if c["status"] == "positive":
        check("restriction" not in r, "extraneous restriction")
        positive(c, n, delta)
    else:
        v = list(map(int, c["vector"]))
        i = c["index"]
        check(
            c["status"] == "negative_minorant"
            and interval(c["rayleigh"])[1] < 0
            and "physical_floor" not in c
            and len(v) == n
            and 0 <= i < n - 1
            and v[i] == 2**384
            and not any(v[:i])
            and r["restriction"]["start"] == i + 1,
            "witness",
        )
        positive(r["restriction"]["certificate"], n - i - 1, delta)

        deficit(r, i, p)
    if r["status"] == YES:
        check("diagnostic" not in r, "unrelated debit")
    scalar(r, delta, n, i, r["status"] == YES)


def analytic(d):
    common(d)
    old = read((PRIOR / "certificates/analysis.json").read_bytes())
    check(
        d["binet"] == old["binet"] and len(d["binet"]["moments"]) == 34, "Binet audit"
    )
    u = d["weighted"]
    check(
        (u["bits"], u["cells"], u["signed"], u["rounds"]) == (320, 8192, 34, 65)
        and u["weights_sha256"]
        == "983cb6eed51fc99575652139dd146c16b29453ce068d9614ca213c34691d619e"
        and u["uniform_global_proved"] is False
        and (u["bound_floor_bits_at_most"], u["lipschitz"], u["half_width_extra_bits"])
        == (600, 7800, 15),
        "weighted assumptions",
    )
    for key, bound in (
        ("strip_norm", "2.8"),
        ("direct_regular", "10"),
        ("direct_at_850", "8.4"),
        ("width_loss", "7800"),
    ):
        check(0 < value(u[key + "_upper"]) < Q(bound), key)
    obstruction196.validate(d["obstruction"])
    arithmetic196.validate(d["arithmetic"])
    for actual, reference in zip(
        d["arithmetic"]["values"][:12], old["arithmetic"]["values"], strict=True
    ):
        check(
            all(
                actual[k] == reference[k]
                for k in ("T", "A", "midpoint", "nodes", "positive")
            ),
            "historical arithmetic",
        )
    check(
        Q(7) < value(u["D_lower"]) <= value(u["D_upper"]) < 8
        and u["source"] == "345/100"
        and u["rise"] == 6144
        and 72 < Q(u["min_weight"]) <= Q(u["max_weight"]) < 165
        and 0 < value(u["R2_upper"]) < 91**2
        and 0 < value(u["singular_coefficient_upper"]) < 88,
        "barrier constants",
    )
    import bridge196

    bridge196.validate(d["bridge"])


def negative_report(r, name):
    d = r["diagnostic"]
    # At d=o=0 no minimization in the high bands or exterior is required.
    a = interval(r["certificate"]["rayleigh"])[0]
    credit = sum(
        -interval(d["components"][k])[1]
        for k in ("high_bands", "exterior_translation", "exterior_log")
    )
    lower = a + credit

    v = list(map(int, r["certificate"]["vector"]))
    val = interval(d["deficit"])[0]
    gain = interval(d["young_gain_fixed_test"])[1]
    check(lower > 0 and val > 0, "restricted witness recovery")
    return dict(
        file=name,
        status=NEG,
        rayleigh=r["certificate"]["rayleigh"],
        schur=r["schur"],
        polynomial_with_higher_modes_zero_floor=dyadic(lower),
        reserve_rebalance=balance196.tune(r),
        low_mass_fraction_outside_log_tests=str(
            Q(
                sum(z * z for z in v[r["cut"] + r["log_columns"] :]),
                sum(z * z for z in v[r["cut"] :]),
            )
        ),
        young_fraction_upper=str(gain / val),
        **d,
    )


def summarize(root):
    certs = Path(root) / "certificates"
    raw = (certs / "analysis.json").read_bytes()
    d = read(raw)
    analytic(d)
    header = dict(stage="M196", base_commit=BASE, **dict.fromkeys(FLAGS, False))
    failures = dict(
        **header,
        band_calibration=[],
        directions=[],
        factorization_retries=[],
        analytic=[
            dict(status="analytic_premise_unproved", name=n)
            for n in (
                "weighted_resolvent_all_windows",
                "subexponential_growth",
                "historical_block_identification",
            )
        ],
        computational_errors=[],
    )
    results = dict(
        **header,
        runtime=dict(python="3.12", python_flint="0.9.0"),
        analysis_sha256=hash_bytes(raw),
        sectors=[],
        windows=[],
        adjacent_extensions=[],
        uniform_weighted_proved=False,
        uniform_t_squared_rule_refuted=True,
        prime_deficit_cutoff=15,
        weighted=d["weighted"],
        arithmetic_A_15=d["arithmetic"]["values"][-1]["A"],
        reserve=reserve196.summary(root),
        channel=channel196.summary(root),
        physical_M96_by_restriction=d["bridge"]["M96_from_M128"],
        physical_S1000_over_S3600_lower=d["bridge"]["physical_S1000_over_S3600_lower"],
        harmonic_compression_only=True,
        fixed_width_strip_limit_proved=True,
        unilateral_rate_equals_sup_real_offset=True,
        rate_zero_proved=False,
        open_premises=[r["name"] for r in failures["analytic"]],
        precision_order=[
            "head",
            "projection",
            "contact",
            "assembly",
            "angular",
            "initial_gram",
        ],
        schur_proposal_bits=[1024, 2048],
        refinement_bits=1536,
        eventual_prime_sign_proved=False,
    )
    validated = {}
    common_inputs = {}
    for stem, (tag, p, profile) in CASES.items():
        name = stem + ".json"
        data = (certs / name).read_bytes()
        r = read(data)
        sector(r, tag, p, profile)
        c = r["certificate"]
        rec = r["schur"]
        signature = [
            r[k]
            for k in (
                "head",
                "active",
                "probes",
                "band_check",
                "boundary",
                "proposal",
                "accounting",
            )
        ]
        check(
            common_inputs.setdefault((tag, p), signature) == signature,
            "moving physical controls",
        )
        if profile == "base":
            failures["band_calibration"].append(dict(file=name, **r["band_check"]))
        if r["status"] == YES:
            bits = r["attempts"][-1]["bits"]
            validated.setdefault((tag, p), []).append((bits, name))
        else:
            failures["directions"].append(negative_report(r, name))
        for item in r["attempts"][:-1]:
            failures["factorization_retries"].append(dict(file=name, **item))
        gram = r.get("restriction", r)["certificate"]
        results["sectors"].append(
            dict(
                file=name,
                sha256=hash_bytes(data),
                width=r["head"]["width"],
                parity=p,
                status=r["status"],
                mixed_reserve=str(down(r["refinement"]["reserve"])),
                exact_head_size=r["cut"],
                reduced_order=r["bands"][0],
                tail_start=r["cut"],
                band_edges=r["bands"],
                exterior_to_infinity=True,
                first_certified_index=r.get("restriction", {}).get("start", 0),
                translations=r["translations"],
                log_columns=r["log_columns"],
                bits=r["bits"],
                physical_floor=c.get("physical_floor"),
                restriction_floor=(
                    gram["physical_floor"] if r["status"] != YES else None
                ),
                gram_residual=gram["gram_error"],
                final_gram_bits=r["attempts"][-1]["precision"],
                floor_on_full_space=r["status"] == YES,
                schur_index=rec["index"],
                schur_lower=rec["sigma_lower"],
                schur_upper=rec["sigma_upper"],
            )
        )
    for tag, (width, *_) in CONFIG.items():
        proofs = []
        for p in (0, 1):
            choices = [
                t
                for (key, parity), vals in validated.items()
                if parity == p and CONFIG[key][0] >= width
                for t in vals
            ]
            if choices:
                bits, name = min(
                    choices, key=lambda x: (x[0], not x[1].startswith(tag))
                )
                proofs.append(dict(parity=p, source=name, floor_bits=bits))
        record = dict(
            half_width=str(width), parities=proofs, full_bilateral=len(proofs) == 2
        )
        results["windows"].append(record)
        if len(proofs) == 2:
            s = max(v["floor_bits"] for v in proofs)
            record["common_floor_bits"] = s
            check(
                536 <= s <= 600 and Q(161, 50) <= 2 * width <= Q(86, 25),
                "strip assumptions",
            )
            results["adjacent_extensions"].append(
                dict(
                    half_width=str(width),
                    increment_bits=s + 15,
                    output_floor_bits=s + 1,
                    lipschitz_total_width=7800,
                )
            )
    if not results["adjacent_extensions"]:
        results["largest_matrix_half_width"] = None
        results["through_half_width"] = None
        results["failure_diagnostics_sha256"] = hash_bytes(encode(failures))
        return results, failures
    last = results["adjacent_extensions"][-1]
    results["largest_matrix_half_width"] = last["half_width"]
    results["through_half_width"] = str(
        Q(last["half_width"]) + Q(2) ** (-last["increment_bits"])
    )
    results["failure_diagnostics_sha256"] = hash_bytes(encode(failures))
    return results, failures
