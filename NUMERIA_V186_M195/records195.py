"""Rational checks on outward endpoints. The Arb reconstruction is separate."""

from pathlib import Path
from fractions import Fraction as Q
from hashlib import sha256
import re, sys

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "NUMERIA_V186_M194"
sys.path.insert(0, str(PRIOR))
from verify194 import (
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
)

BASE = "f5a53e0bf40bbab05e08a3296c5ba2500b86f52c"
FLAGS = (
    "S30_bridge",
    "full_1050",
    "L2_certified",
    "L3_certified",
    "RH_certified",
    "arbitrary_windows_certified",
)
CONFIG = {
    "168": (
        Q(42, 25),
        1344,
        304,
        "e16e736708c26c1ecdb3281c7a2c451d33d2a25a1221e3ed56e5f50303a0dc14",
    ),
    "169": (
        Q(169, 100),
        1472,
        302,
        "20619bc624ca81bfcca56fe0c981b05ef578442d574e127dce45a06f1a9eb801",
    ),
}
PROFILES = {"base": (1536, 384, 5120), "expanded": (2048, 512, 6656)}
CASES = {f"{tag}-{p}": (tag, p, "base") for tag in CONFIG for p in (0, 1)}
CASES.update({f"expanded-{p}": ("169", p, "expanded") for p in (0, 1)})
YES = "certified_positive"
NEG = "negative_direction_of_minorant"


def hash_bytes(raw):
    return sha256(raw).hexdigest()


def common(d):
    check(d["base_commit"] == BASE and d["stage"] == "M195", "source")
    check(all(d[key] is False for key in FLAGS), "global implication")


def probes(rows, tag, a):
    check(
        [(r["q"], r["base"]) for r in rows] == [(27, 3), (29, 29), (31, 31)], "probes"
    )
    for row in rows:
        x, y = interval(row["threshold"])
        lo, hi = interval(row["gap"])
        l, h = interval(row["weight"])
        check(0 < l <= h and max(2 * (a - y), lo) <= min(hi, 2 * (a - x)), "threshold")
        if row["q"] == 29:
            check(
                Q("1.6836479149932369") < x < y < Q("1.6836479149932371")
                and Q(".62529113789151") < l < h < Q(".62529113789152")
                and max(29 * l * l, 4 * x * x) <= min(29 * h * h, 4 * y * y),
                "weight of 29",
            )
        el, eh = interval(row["even"])
        ol, oh = interval(row["odd"])
        enabled = row["q"] == 27 or (tag == "169" and row["q"] == 29)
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


def scalar(rec, delta, n, i, success):
    c = rec["schur"]
    check(
        c["index"] == i
        and c["complement_size"] == n - i - 1
        and down(c["ell"]) == delta
        and re.fullmatch("[a-f0-9]{64}", c["trial_digest"]),
        "complementary space",
    )
    a, b = interval(c["trial"])
    l, h = down(c["sigma_lower"]), up(c["sigma_upper"])
    loss = up(c["residual_debit_upper"])
    check(
        0 <= up(c["norm2_squared_upper"]) <= loss * delta and l <= a - loss <= b <= h,
        "Mandl residual",
    )
    check(l > 0 if success else h < 0, "Schur sign")


def deficit(rec, i, p):
    d = rec["diagnostic"]
    check(
        d["physical_negative_inferred"] is False
        and (d["index"], d["degree"]) == (i, 2 * i + p),
        "scope",
    )
    costs = d["components"]
    check(
        set(costs)
        == set(
            "head mixed low log_linear translation_linear high_bands log_metric translation_metric exterior_translation exterior_log mixed_debit power_recovery reserve_return mixed_increment".split()
        ),
        "costs",
    )
    a, b = interval(rec["certificate"]["rayleigh"])
    l, h = interval(d["deficit"])
    x, y = interval(d["sum"])
    tot = [sum(interval(t)[j] for t in costs.values()) for j in (0, 1)]
    check(max(a, -h, x, tot[0]) <= min(b, -l, y, tot[1]) and y < 0 and l > 0, "deficit")
    vec = list(map(int, rec["certificate"]["vector"]))
    sq = sum(z * z for z in vec)
    check(
        down(rec["schur"]["sigma_lower"]) <= b * sq / vec[i] ** 2, "Schur and witness"
    )
    x = Q(sum(z * z for z in vec[: rec["cut"]]), sq)
    s, t = down(rec["accounting"]["reserve"]), down(rec["refinement"]["reserve"])
    lo, hi = interval(costs["reserve_return"])
    check(lo <= 2 * (s - t) * (1 - x) <= hi, "direction and reserve return")
    e = (up(rec["accounting"]["eps"]) + up(rec["accounting"]["rho"])) ** 2
    lo, hi = interval(costs["mixed_increment"])
    check(lo <= -x * e * (1 / t - 1 / s) <= hi, "direction and mixed correction")
    y = Q(rec["young"])

    def saving(j):
        w = Q(2) ** j
        ranges = []
        for key, factor in (
            ("exterior_translation", (w - y) / (1 + y)),
            ("exterior_log", (1 / w - 1 / y) / (1 + 1 / y)),
        ):
            ranges.append(sorted(z * factor for z in interval(costs[key])))
        return tuple(sum(x) for x in zip(*ranges, strict=True))

    j = d["young_exponent"]
    check(type(j) is int and -18 <= j <= 4, "Young exponent")
    l, h = interval(d["young_gain_fixed_test"])
    a, b = saving(j)
    check(
        max(a, l, 0) <= min(h, b)
        and all(k == j or saving(k)[1] < a for k in range(-18, 5)),
        "Young diagnostic",
    )


def sector(r, tag, p, profile="base"):
    common(r)
    a, n, end, pin = CONFIG[tag]
    u, k, projection = PROFILES[profile]
    h, bits = 256, 3136
    check(
        r["tag"] == tag
        and r["parity"] == p
        and type(r["parity"]) is int
        and r["profile"] == profile,
        "sector",
    )
    head = r["head"]
    terms = PRIMES + ([[29, 29]] if tag == "169" else [])
    probes(r["probes"], tag, a)
    check(hash_bytes(encode(head["cap"])) == pin, "integer Schur sweep")
    calibration = r["band_check"]
    check(
        (
            calibration["initial_cut"],
            calibration["initial_panel"],
            calibration["panel_end"],
        )
        == (1088, 309, end)
        and interval(calibration["initial"])[1] < 0
        and interval(calibration["previous"])[1]
        < Q(calibration["target"])
        == Q(3, 25)
        < interval(calibration["selected"])[0]
        and end * a < 512 < 309 * a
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
        and t == Q(2) ** -49,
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
        == [(s - 12 * p, prec) for s, prec in [(484, 1536), (536, 1792), (584, 2048)]][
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
    old = read((PRIOR / "analysis.json").read_bytes())
    check(
        d["binet"] == old["binet"] and len(d["binet"]["moments"]) == 34, "Binet audit"
    )
    u = d["uniform"]
    check(
        u["projection_condition_globally_refuted"] is True
        and u["weighted_uniform_proved"] is False
        and u["arbitrary_windows_certified"] is False
        and (u["grid_cells"], u["signed_shifts"]) == (4096, 32)
        and (u["lower_width"], u["upper_width"], u["input_width_at_most"])
        == ("161/50", "339/100", "169/50")
        and (
            u["first_S"],
            u["lipschitz_bits"],
            u["half_width_extra_bits"],
            u["floor_loss_bits"],
        )
        == (484, 14, 16, 1)
        and value(u["row_slack_lower"]) > Q("1.42")
        and Q("7.96") < value(u["barrier_D_lower"]) <= value(u["barrier_D_upper"]) < 8,
        "edge proof",
    )
    for key, limit in dict(
        barrier_loss="0.064",
        row_mass="8.321",
        row_squares="4.97",
        close_pair=349,
        kernel=129,
        translated_kernel=313,
        pointwise_factor=45,
        semigroup_norm_squared=2**86,
        strip_norm=4,
        increment_cost=2**14,
    ).items():
        check(0 < value(u[key + "_upper"]) < Q(limit), "analytic constant " + key)
    rows = u["conditional_spectral_checks"]
    check(
        [(s["start_hundredths"], s["required_floor_bits_at_most"]) for s in rows]
        == [(322, 607), (330, 630), (336, 648), (338, 654)]
        and u["weighted_floor_bits_at_most"] == 1100,
        "local projection hypotheses",
    )
    for row in rows:
        for key in (
            "small_t_ratio_upper",
            "large_t_ratio_upper",
            "weighted_ratio_at_1100_upper",
        ):
            check(0 < value(row[key]) < 1, "projection ratio")
    z = d["sampling"]
    check(
        z["conditional_on_RH"] is True
        and z["unconditional_global_floor"] is False
        and (z["threshold"], z["second_moment"], z["density_times_pi"])
        == ("7/4", "1/12", "2/7"),
        "conditional sampling",
    )
    pairs = z["pairs"]
    l, h = interval(pairs["nu"])
    x, y = interval(pairs["threshold"])
    check(
        pairs["conditional_on_RH"] is True
        and Q(".83874020") < l < h < Q(".83874021")
        and Q("1.1922643017850255") < x < y < Q("1.1922643017850256")
        and x * l <= 1 <= y * h,
        "pair refinement",
    )
    a = d["arithmetic"]
    check(
        a["finite_only"] is True
        and a["subexponential_bound_proved"] is False
        and a["eventual_prime_sign_proved"] is False
        and a["length"] == "161/100"
        and (a["bits"], a["grid"]) == (384, 192),
        "arithmetic scope",
    )
    rows = a["values"]
    check(len(rows) == 12, "cutoffs")
    for row, prior in zip(rows[:9], old["finite_deficit"]["values"], strict=True):
        check(all(row[key] == v for key, v in prior.items()), "independent comparison")
    check(
        [(r["nodes"], r["positive"]) for r in rows[9:]]
        == [(27594, 14126), (68767, 31984), (172567, 88631)],
        "knot counts",
    )
    prev = Q(0)
    for t, row in enumerate(rows, 2):
        l, h = interval(row["A"])
        i, j = interval(row["integral_positive_B0"])
        x, y = interval(row["difference"])
        check(
            row["T"] == t
            and prev < l < h
            and h - l == Q(2) ** -192
            and 0 < i <= j
            and max(l - j, x) <= min(h - i, y),
            "arithmetic interval",
        )
        prev = h
    centers = a["prime_centers"]
    check(
        (centers["stop"], centers["count"], centers["argmin"]) == (13, 37125, 319567)
        and centers["all_positive"] is True
        and Q(".83383135")
        < value(a["prime_continuous_lower"])
        <= interval(centers["minimum"])[0]
        and interval(a["rectangle_diagonal"]["upper"])[1] < Q(".084"),
        "prime-center scope",
    )
    b = d["bridge"]
    check(
        b["conditional_block_only"] is True
        and b["missing_intermediate_dimension"] == 2600
        and all(
            b[k] is False
            for k in (
                *FLAGS[:-1],
                "K400_reconstructed",
                "trace_recomputed",
                "V86_spectral_recomputed",
            )
        )
        and (
            b["quadrature"]["moments"],
            b["quadrature"]["panels"],
            b["quadrature"]["omitted"],
            b["ordinary"]["cells"],
        )
        == (288, 349, 95, 36990)
        and (b["exceptional"]["rank_upper"], b["exceptional"]["recovered_coefficient"])
        == (66, "1023/16384")
        and (b["remote"]["cut"], b["remote"]["trace_norm_squared_assumption"])
        == (3600, 128)
        and [r["parity"] for r in b["parities"]] == [0, 1]
        and all(
            value(r["unused_e_lower"]) > Q(1, 10**8)
            and r["conditional_gain_dimensions_min"] == 334
            for r in b["parities"]
        ),
        "bridge scope",
    )


def dyadic(q):
    den = q.denominator
    check(den & (den - 1) == 0, "non-dyadic")
    return [str(q.numerator), 1 - den.bit_length()]


def negative_report(r, name):
    d = r["diagnostic"]
    # At d=o=0 no minimization in the high bands or exterior is required.
    a = interval(r["certificate"]["rayleigh"])[0]
    credit = sum(
        -interval(d["components"][k])[1]
        for k in ("high_bands", "exterior_translation", "exterior_log")
    )
    lower = a + credit
    # Independent tangent t=w=0, with the original reserve, no power recovery.
    v = list(map(int, r["certificate"]["vector"]))
    x2 = Q(sum(z * z for z in v[: r["cut"]]), sum(z * z for z in v))
    unlifted = sum(
        interval(d["components"][key])[0] for key in ("head", "mixed", "low")
    ) - x2 * up(r["accounting"]["error"])
    check(unlifted > 0, "unlifted physical polynomial")
    val = interval(d["deficit"])[0]
    gain = interval(d["young_gain_fixed_test"])[1]
    check(lower > 0 and val > 0, "restricted witness recovery")
    return dict(
        file=name,
        status=NEG,
        rayleigh=r["certificate"]["rayleigh"],
        schur=r["schur"],
        polynomial_with_higher_modes_zero_floor=dyadic(lower),
        unlifted_polynomial_floor=str(unlifted),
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
    header = dict(stage="M195", base_commit=BASE, **dict.fromkeys(FLAGS, False))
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
        prime_deficit_cutoff=13,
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
                "refinement",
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
            check(484 <= s <= 607 and 2 * width <= Q(169, 50), "strip assumptions")
            results["adjacent_extensions"].append(
                dict(
                    half_width=str(width),
                    increment_bits=s + 16,
                    output_floor_bits=s + 1,
                    local_t_squared_from_total_width="161/50",
                )
            )
    last = results["adjacent_extensions"][-1]
    results["largest_matrix_half_width"] = last["half_width"]
    results["through_half_width"] = str(
        Q(last["half_width"]) + Q(2) ** (-last["increment_bits"])
    )
    results["failure_diagnostics_sha256"] = hash_bytes(encode(failures))
    return results, failures
