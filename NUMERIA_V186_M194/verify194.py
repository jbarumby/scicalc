"""Rational certificate consistency, separate from the full Arb replay."""

from fractions import Fraction as Q
from pathlib import Path
from math import comb
from hashlib import sha256
import json
import re

HERE = Path(__file__).resolve().parent
BASE = "8a638519100e763f702c88378b430271f59c7ea6"
FLAGS = ("S30_bridge", "full_1050", "L2_certified", "L3_certified", "RH_certified")
CASES = {
    "162": (Q(81, 50), 224, 864, 1024, 144, 2816, 275, (448, 436)),
    "165": (Q(33, 20), 256, 1088, 1088, 160, 3136, 309, (484, 472)),
}
TRIALS = {"lift": (1088, 320, 4096), "wide": (1536, 384, 5120)}
PROFILES = (*CASES, *TRIALS)
PRIMES = [
    [2, 2],
    [3, 3],
    [4, 2],
    [5, 5],
    [7, 7],
    [8, 2],
    [9, 3],
    [11, 11],
    [13, 13],
    [16, 2],
    [17, 17],
    [19, 19],
    [23, 23],
    [25, 5],
    [27, 3],
]
FUZZ = 1 + Q(2) ** -720


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read(raw):
    def pairs(items):
        out = dict(items)
        check(len(out) == len(items), "duplicate key")
        return out

    def fail(value):
        raise ValueError(value)

    return json.loads(raw, object_pairs_hook=pairs, parse_constant=fail)


def encode(data):
    return (json.dumps(data, sort_keys=True, indent=2) + "\n").encode()


def value(data):
    m, e = data
    check(str(int(m)) == m and type(e) is int and abs(e) < 1000000, "dyadic encoding")
    return int(m) * Q(2) ** e


def interval(data):
    lo, hi = value(data["lo"]), value(data["hi"])
    check(lo <= hi, "reversed bounds")
    return lo, hi


def up(data):
    v = value(data["dyadic"])
    check(v <= Q(data["decimal_up"]), "directed ceiling")
    return v


def down(data):
    v = value(data["dyadic"])
    check(v >= Q(data["decimal_down"]), "directed floor")
    return v


def common(data):
    check(data["base_commit"] == BASE and data["stage"] == "M194", "source")
    check(all(data[k] is False for k in FLAGS), "unproved implication")


def rational_constants():
    B = [Q(1)]
    for n in range(1, 69):
        B.append(-sum(comb(n + 1, i) * B[i] for i in range(n)) / (n + 1))
    moments = [abs(B[2 * i]) / (4 * i) for i in range(1, 35)]
    # Expand the elementary part and each shifted term independently.
    coeff = []
    for j in range(1, 33):
        x = Q((-1) ** (j - 1), 4**j) * (Q(1, 2 * j) - 2)
        x += sum(
            (-1) ** (j + 1)
            * 4**i
            * B[2 * i]
            * comb(2 * j - 1, 2 * i - 1)
            / (2 * i * 4 ** (j - i))
            for i in range(1, j + 1)
        )
        check(x < 0, "coefficient sign")
        coeff.append(x)
    C = (Q(1, 66) + 2) / 4**33
    C += sum(
        2 * 4**i * moments[i - 1] * comb(65, 2 * i - 1) / 4 ** (33 - i)
        for i in range(1, 33)
    )
    C += 2 * 4**32 * (48 * moments[32] + Q(4, 11) * moments[33])
    return B, moments, coeff, C


def verify_analysis(d):
    common(d)
    check(d["arbitrary_windows_certified"] is False, "unbounded domain")
    B, moments, c, C = rational_constants()
    b = d["binet"]
    check(
        list(map(Q, b["coefficients"])) == c
        and Q(b["C"]) == C
        and len(b["moments"]) == 34,
        "Binet",
    )
    for i, m in enumerate(b["moments"], 1):
        y = moments[i - 1]
        check(
            m["k"] == i
            and Q(m["bernoulli"]) == B[2 * i]
            and Q(m["moment"]) == y
            and value(m["gamma_zeta_lo"]) <= y <= value(m["gamma_zeta_hi"]),
            "moment",
        )
    tl, th = interval(d["threshold"])
    check(Q("1.6479184330021645") < tl < th < Q("1.6479184330021646"), "log 27 / 2")
    for tag, (a, *_) in CASES.items():
        samples = d["crossings"][tag]
        check(
            [(x["q"], x["prime"]) for x in samples] == [(25, 5), (27, 3), (29, 29)],
            "contacts",
        )
        for x in samples:
            l, h = interval(x["gap"])
            el, eh = interval(x["even"])
            ol, oh = interval(x["odd"])
            active = x["q"] == 25 or (x["q"] == 27 and tag == "165")
            check(
                (
                    (l > 0 and eh < 0 < ol)
                    if active
                    else (h < 0 and el == eh == ol == oh == 0)
                ),
                "contact sign",
            )
            if x["q"] == 27:
                check(
                    max(l, 2 * (a - th)) <= min(h, 2 * (a - tl))
                    and Q("0.2114") < interval(x["weight"])[0] < Q("0.2115"),
                    "27 weight",
                )
    t = d["moments"]
    check(
        (t["target_bits"], t["last_degree"], t["explicit_gamma_terms"]) == (192, 8, 32),
        "Taylor",
    )
    check(
        [Q(x["half_width"]) for x in t["cases"]] == [Q(81, 50), Q(33, 20), 3, 10, 100],
        "width checks",
    )
    for i, x in enumerate(t["cases"]):
        check(
            x["panels"] == len(x["orders"]) == [3, 3, 4, 6, 9][i]
            and x["hurwitz_overlaps"] == len(x["moments"]) == 9
            and x["s44_contour_valid"] is (i < 2)
            and x["s44_overlaps"] == (9 if i < 2 else 0)
            and 0 < value(x["tail_upper"]) < Q(2) ** -195
            and 0 < value(x["radius_upper"]) < Q(2) ** -192,
            "moment scope",
        )
        for lo, hi in x["moments"]:
            check(
                0 < value(lo) <= value(hi) and value(hi) - value(lo) < Q(2) ** -190,
                "Taylor intervals",
            )
    step = d["adjacent_strip"]
    check(
        step["uniform_hypothesis_proved"] is False
        and 0 < up(step["c2"]) < 14
        and 0 < up(step["c4"]) < 32
        and 0 < up(step["K"]) < 34,
        "edge projection",
    )
    check(
        [x["hundredths"] for x in step["isolated"]] == [2, 6, 8]
        and all(
            down(x["lower"]) > v
            for x, v in zip(step["isolated"], map(Q, ("1.4869", "0.3683", "0.0707")))
        ),
        "edge diagonal",
    )
    check(
        [x["required_floor_bits"] for x in step["implications"]] == [432, 448, 484],
        "step hypotheses",
    )
    for x in step["implications"]:
        S = x["required_floor_bits"]
        check(
            (x["half_width_increment_bits"], x["output_floor_bits"])
            == (2 * S + 183, S + 1)
            and down(x["new_strip_floor"]) > 1,
            "step exponents",
        )
    heat = d["semigroup"]
    check(
        (heat["first_S"], heat["last_S"], heat["checked"]) == (432, 484, 53)
        and heat["uniform_hypothesis_proved"] is False
        and heat["full_width_extra_bits"] == 102
        and heat["half_width_extra_bits"] == 103
        and heat["floor_loss_bits"] == 1
        and 0 < value(heat["mass_upper"]) < 45
        and 0 < value(heat["projection_squared_upper"]) < 2**86
        and 0 < value(heat["kernel_upper"]) < 27
        and 0 < value(heat["c2_upper"]) < 5
        and 0 < value(heat["b_low_upper"]) < 1
        and value(heat["strip_floor_lower"]) > 298,
        "semigroup step",
    )
    z = d["finite_deficit"]
    check(z["finite_only"] is True and z["length"] == "161/100", "finite scope")
    counts = [
        (4, 4),
        (24, 20),
        (67, 47),
        (156, 103),
        (353, 183),
        (816, 391),
        (1919, 936),
        (4602, 2641),
        (11201, 5915),
    ]
    check(len(z["values"]) == len(counts), "cutoffs")
    previous = 0
    for t, row in enumerate(z["values"], 2):
        lo, hi = interval(row["A"])
        check(
            row["T"] == t
            and (row["nodes"], row["positive"]) == counts[t - 2]
            and previous < lo < hi
            and hi - lo <= Q(2) ** -191,
            "finite deficit",
        )
        previous = hi
    r = d["rectangles"]
    y = r["continuous"]
    check(
        r["restricted_only"] is True
        and r["global_growth_proved"] is False
        and r["length"] == "161/100"
        and r["half_width_range"] == ["161/100", "6"]
        and r["prime_powers"] == 15040
        and y["knots"] == 19475
        and y["panels"] == 20598
        and re.fullmatch("[a-f0-9]{64}", y["panel_sha256"]),
        "rectangular scope",
    )
    for name in ("even", "odd"):
        check(value(y[name + "_floor"]) > Q(1, 64), "rectangle floor")
    for name in ("a161", "a162", "before27", "at27", "after27", "a165"):
        s = r["samples"][name]
        a, b = interval(s["prime_27"])
        check(a > 0 if name in ("after27", "a165") else a == b == 0, "premature 27")
        check(
            all(interval(s[x])[0] > Q(1, 64) for x in ("even", "odd")),
            "rectangle probes",
        )


def verify_primitive(data, a, n):
    _, _, coeff, C = rational_constants()
    check(
        (data["order"], data["extended_order"], data["start_degree"]) == (20, 32, n),
        "primitive cut",
    )
    check(
        [x["power"] for x in data["charges"]] == list(range(42, 67, 2)),
        "primitive order",
    )
    product = Q(1)
    total = 0
    for i in range(1, 67):
        degree = n - i + 1
        product *= 4 * a * a / ((2 * degree - 1) * (2 * degree + 3))
        if i >= 42 and i % 2 == 0:
            x = data["charges"][i // 2 - 21]
            c = -coeff[i // 2 - 1] if i < 66 else C
            v = up(x["charge"])
            check(
                Q(x["coefficient"]) == c
                and v > 0
                and c * c * product <= v * v <= c * c * product * FUZZ,
                "primitive enclosure",
            )
            total += v
    return total


def positive(c, size, delta):
    check(
        c["status"] == "positive"
        and down(c["physical_floor"]) == down(c["shift"]) == delta
        and 0 <= up(c["gram_error"]) < delta < Q(2) ** -49
        and re.fullmatch("[a-f0-9]{64}", c["factor_digest"]),
        "Gram",
    )
    j = 0
    for block in c["blocks"]:
        check(
            block["start"] == j
            and 0 < block["count"] <= 24
            and down(block["minimum"]) > 0,
            "Cholesky block",
        )
        j += block["count"]
    check(j == size, "Gram coverage")


def verify_sector(r, profile, p):
    common(r)
    tag = "165" if profile in TRIALS else profile
    a, h, n, u, k, bits, end, exps = CASES[tag]
    u, k, projection = TRIALS.get(profile, (u, k, 4096))
    check(r["tag"] == tag and r["parity"] == p and p in (0, 1), "case")
    head = r["head"]
    terms = PRIMES if tag == "165" else PRIMES[:-1]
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
        == sorted((q, s) for q, _ in terms for s in (-1, 1))
        and Q(cap["cap"])
        == Q(
            [
                "245075662357586362015677597/48705954306856145785978880",
                "390302270821186704058716925/74696794222831583560204288",
            ][tag == "165"]
        ),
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
    delta = Q(2) ** -exps[p]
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


def verify_loss(d, root):
    check(
        d["isolated_log_only"] is True
        and d["coupled_gain_certified"] is False
        and (d["bits"], d["width"], d["cut"], d["stop"]) == (384, "33/20", 256, 1088)
        and len(d["sectors"]) == 2,
        "loss scope",
    )
    for p, row in enumerate(d["sectors"]):
        raw = (root / f"165-{p}.json").read_bytes()
        old = read(raw)["certificate"]
        check(
            sha256(raw).hexdigest() == row["source_sha256"]
            and row["parity"] == p
            and row["index"] == old["index"] == (16, 18)[p],
            "witness provenance",
        )
        lo, hi = interval(row["original_minorant"])
        a, b = interval(old["rayleigh"])
        check(lo <= a <= b <= hi < 0, "witness sign")
        m = row["metric"]
        check(
            m["size"] == 384
            and 0 <= up(m["gram_error"]) < down(m["floor"]) == Q(2) ** -176
            and re.fullmatch("[a-f0-9]{64}", m["factor_digest"]),
            "log metric",
        )
        l, h = interval(row["log_energy"])
        tests = row["tests"]
        check([t["k"] for t in tests] == [160, 320, 384], "trial sizes")
        first, last = interval(tests[0]["isolated_loss"])
        prev = l
        for t in tests:
            k = t["k"]
            r, s = interval(t["isolated_loss"])
            g, j = interval(t["gain_over_160"])
            x, y = interval(t["projected"])
            check(
                0 < r <= s < prev
                and (s - r) * 2**95 < r
                and 0 < x <= y
                and max(x + r, l) <= min(y + s, h)
                and 0 <= up(t["residual_debit"]) < r
                and max(first - s, g) <= min(last - r, j)
                and (g == j == 0 if k == 160 else g > 0),
                "loss and gain",
            )
            prev = r
            comp = t["compressed"]
            v = list(map(int, old["vector"]))
            shift = max(abs(i).bit_length() for i in v[256 + k :])
            scale = sum(i * i for i in v) * Q(2) ** (-2 * shift)
            u, w = interval(comp["schur"])
            check(
                (comp["first"], comp["stop"], comp["denominator_bits"])
                == (256 + k, 1088, shift)
                and 0 < u <= w < interval(comp["diagonal"])[0]
                and max(u, r * scale) <= min(w, s * scale)
                and 0 <= up(comp["residual_debit"]) < u
                and interval(comp["isolated_loss"]) == (0, 0),
                "one-column Schur",
            )
        check(
            0 < down(row["physical_polynomial_lower"]) <= lo + first,
            "witness polynomial",
        )


def summarize(root):
    raw = (root / "analysis.json").read_bytes()
    ev = read(raw)
    verify_analysis(ev)
    loss = (root / "logloss.json").read_bytes()
    verify_loss(read(loss), root)
    entries = []
    controls, validated, steps = {}, {}, []
    for profile in PROFILES:
        tag = "165" if profile in TRIALS else profile
        width = CASES[tag][0]
        for p in (0, 1):
            name = f"{profile}-{p}.json"
            data = (root / name).read_bytes()
            r = read(data)
            verify_sector(r, profile, p)
            cap = r["head"]["cap"]
            check(controls.setdefault(tag, cap) == cap, "common spatial cap")
            fixed = [r[k] for k in ("head", "active", "boundary", "refinement")]
            fixed.extend(
                r["accounting"][k]
                for k in ("eps", "rho", "tail_loss", "error", "ledger")
            )
            check(
                controls.setdefault((tag, p), fixed) == fixed, "physical inputs moved"
            )
            c = r["certificate"]
            if c["status"] == "positive":
                validated.setdefault(width, {}).setdefault(p, name)
            entries.append(
                dict(
                    file=name,
                    parity=p,
                    width=str(width),
                    sha256=sha256(data).hexdigest(),
                    log_columns=r["log_columns"],
                    translations=r["translations"],
                    status=c["status"],
                    physical_floor=c.get("physical_floor"),
                    gram_error=c.get("gram_error"),
                    negative_rayleigh=c.get("rayleigh"),
                    certified_tail_start=r.get("restriction", {}).get("start", 0),
                )
            )
    largest = Q(161, 100)
    heat = ev["semigroup"]
    for width, *_, exps in CASES.values():
        proofs = validated.get(width, {})
        if set(proofs) != {0, 1}:
            continue
        largest = max(largest, width)
        S = max(exps)
        check(
            heat["first_S"] <= S <= heat["last_S"]
            and Q(161, 100) <= width <= Q(33, 20),
            "local step range",
        )
        steps.append(
            dict(
                from_half_width=str(width),
                parity_files=[proofs[0], proofs[1]],
                input_floor_bits=S,
                half_width_increment_bits=S + heat["half_width_extra_bits"],
                output_floor_bits=S + heat["floor_loss_bits"],
            )
        )
    return dict(
        stage="M194",
        base_commit=BASE,
        largest_matrix_half_width=str(largest),
        through_half_width=str(
            max(
                [
                    largest,
                    *(
                        Q(x["from_half_width"])
                        + Q(2) ** -x["half_width_increment_bits"]
                        for x in steps
                    ),
                ]
            )
        ),
        adjacent_extensions=steps,
        sectors=entries,
        analysis_sha256=sha256(raw).hexdigest(),
        witness_analysis_sha256=sha256(loss).hexdigest(),
        original_witness_polynomials_positive=True,
        rectangles_restricted_only=True,
        arbitrary_windows_certified=False,
        **dict.fromkeys(FLAGS, False),
    )


if __name__ == "__main__":
    check(
        encode(summarize(HERE)) == (HERE / "RESULTS.json").read_bytes(),
        "summary mismatch",
    )
    print("Record checks passed. Arithmetic replay is separate.")
