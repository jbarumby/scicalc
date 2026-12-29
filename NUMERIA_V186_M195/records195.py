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
    check(
        -18 <= d["young_exponent"] <= 4
        and interval(d["young_gain_fixed_test"])[1] >= 0,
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
