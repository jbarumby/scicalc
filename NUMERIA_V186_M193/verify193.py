"""Exact record checks. Only arithmetic regeneration can check the matrices."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import re

BASE = "768b7a70fba1c45d3570958719f60f155a8e2054"
FALSE = ("S30_bridge", "full_1050", "L2_certified", "L3_certified", "RH_certified")
HERE = Path(__file__).resolve().parent
WIDTHS = {
    "S37": Q(
        "1.567747107964574845403376415905098059221190157420217870999317688741496622992424149099200547"
    ),
    "pre25": Q(8, 5),
    "post25": Q(161, 100),
}
EXPS = {"S37": (376, 364), "pre25": (416, 404), "post25": (432, 420)}
POWERS = [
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
]
PIN_J = "38cf8e9e007a13427b3d0f8173b15a000ee8f0817d8df4225a097889f4691c82"


def check(cond, label):
    if not cond:
        raise ValueError(label)


def load(raw):
    def unique(items):
        obj = dict(items)
        check(len(items) == len(obj), "duplicate key")
        return obj

    return json.loads(raw, object_pairs_hook=unique)


def encoded(obj):
    return (json.dumps(obj, sort_keys=True, indent=2) + "\n").encode()


def val(x):
    m, e = x
    return int(m) * Q(2) ** e


def down(x):
    out = val(x["dyadic"])
    check(Q(x["decimal_down"]) <= out, "lower bound")
    return out


def up(x):
    out = val(x["dyadic"])
    check(Q(x["decimal_up"]) >= out, "upper bound")
    return out


def interval(x):
    l, h = val(x["lo"]), val(x["hi"])
    check(l <= h, "reversed interval")
    return l, h


def flags(obj):
    check(all(obj[k] is False for k in FALSE), "unsupported extrapolation")


def source(obj):
    flags(obj)
    check(obj["base_commit"] == BASE and obj["stage"] == "M193-S37", "origin")


def verify_evidence(obj):
    source(obj)
    check(obj["J3600_member_sha256"] == PIN_J, "J3600")
    geom = obj["geometry"]
    flags(geom)
    check(
        Q(geom["width"]) == WIDTHS["S37"]
        and geom["physical_E1050_Q1050_certified"] is True
        and geom["physical_schur_1050_certified"] is True,
        "physical transfer",
    )
    check(
        geom["geometry_S30"]
        == dict(legendre=1000, moments=12, dimension=1012, far_cut=3600, schur=400),
        "S30 geometry",
    )
    spatial = obj["spatial"]
    check(
        Q(spatial["recipe"]["cap"])
        == Q(spatial["peak_numerator"], (2**48) * spatial["peak_weight"])
        and len(spatial["ordered_jumps"]) == 26,
        "original spatial witness",
    )
    check(len(obj["dyadic"]) == len(geom["sectors"]) == 2, "sectors")
    for p, r in enumerate(geom["sectors"]):
        delta = Q(2) ** -EXPS["S37"][p]
        d = obj["dyadic"][p]
        check(
            d["parity"] == p
            and Q(d["delta"]) == delta
            and Q(d["ell"]) == 16 * delta
            and (d["k"], d["n"]) == [(181, 12), (174, 10)][p],
            "dyadic witness",
        )
        check(
            r["parity"] == p
            and r["overlap_J3600"] == r["coordinates"] == 5400
            and r["overlap_V127"] == 600
            and r["gram_entries"] == 144,
            "coordinate overlap",
        )
        check(
            r["J_plus_rank"] == 12
            and r["new_directions_orthogonal_to_enriched_1000"] == 38,
            "rank",
        )
        check(
            val(r["physical_E1050_floor"])
            == val(r["physical_schur_1050_floor"])
            == delta,
            "1050",
        )
        check(
            set(r["pivots"]) == {"metric_1000", "metric_1050", "addition", "rank"}
            and all(val(x) > 0 for x in r["pivots"].values()),
            "Gram pivots",
        )
        reserve = val(r["physical_schur_193_to_1049_floor"])
        check(reserve == Q(2) ** -30, "anisotropic tail floor")
        for name, floor, field in (
            ("metric_1000", Q(41, 50), "enriched_schur_400_floor"),
            ("metric_1050", Q(79, 100), "enriched_schur_450_floor"),
            ("addition", Q(24, 25), "enriched_last_50_floor"),
        ):
            check(
                reserve * floor * (1 - Q(2) ** -1350)
                <= val(r[field])
                <= reserve * floor,
                "enriched floor",
            )
            l, h = map(val, r["minimum_eigenvalue"][name])
            check(floor <= l < h <= 1 and h - l == Q(2) ** -56, "spectral enclosure")
        check([x["cut"] for x in r["embeddings"]] == [1000, 1050], "basis cut")
        channels = r["physical_S32"]
        check(
            Q(31, 100) < val(channels["B_floor"]) <= 5 - Q(spatial["recipe"]["cap"])
            and 0 < val(channels["U_squared_upper"]) < 21
            and delta / 22
            < val(channels["birman_schwinger_gap"])
            <= delta / (21 + delta),
            "S32 channels",
        )
        for cut, pole in zip(
            (600, 1000, 1050),
            [r["pole_600"]] + [e["pole"] for e in r["embeddings"]],
            strict=True,
        ):
            lo, hi = map(val, pole["residual"])
            check(
                pole["cut"] == cut
                and pole["first_degree"] == 2 * cut + p
                and pole["sign"] == (-1) ** p
                and 0 < val(pole["projection2_upper"]) < Q(1, 2)
                and 0 < lo < hi < val(pole["operator_error_upper"]) < Q(2) ** -12000,
                "pole localization",
            )
        for e in r["embeddings"]:
            lo, hi = map(val, e["projection_leakage_squared"])
            check(
                Q(9999999, 10000000) < lo < hi < 1 and hi - lo == Q(2) ** -128,
                "projection leakage",
            )
            check(
                e["isometry_entries"] == e["factor_overlaps"] == 144
                and val(e["gram_floor"]) > 0
                and 0 <= val(e["max_defect_upper"]) < Q(2) ** -380,
                "isometry",
            )
        check(
            [x["first"] for x in r["tail"]] == [1000, 1050]
            and val(r["tail"][0]["floor"]) > Q(625, 1000)
            and val(r["tail"][1]["floor"]) > Q(674, 1000),
            "tail",
        )
        for tag in WIDTHS:
            probes = obj["contacts"][tag][p]
            check(
                [(x["power"], x["prime"]) for x in probes]
                == [(23, 23), (25, 5), (27, 3)],
                "probes",
            )
            for x in probes:
                q = x["power"]
                active = q == 23 or (q == 25 and tag == "post25")
                l, h = interval(x["signed_gap"])
                a, b = interval(x["signed_head_entry"])
                check(
                    (
                        (l > 0 and (b < 0 if p == 0 else a > 0))
                        if active
                        else (h < 0 and a == b == 0)
                    ),
                    "contact sign",
                )


def verify_sector(record, tag, p):
    source(record)
    check(record["tag"] == tag and record["parity"] == p and p in (0, 1), "sector")
    powers = POWERS + ([[25, 5]] if tag == "post25" else [])
    check(record["active"] == powers and record["cut"] == 193, "support or gap")
    h = record["head"]
    check(Q(h["width"]) == WIDTHS[tag] and h["p"] == p and h["bits"] == 2432, "width")
    check(
        h["quad"]
        == dict(
            polynomial_degree=768 + 2 * p,
            exact_Gauss_Legendre_order=385 + p,
            pieces=2 * len(powers) + 1,
        ),
        "head",
    )
    n, r, k, last = (600, 864, 96, 242) if tag == "S37" else (768, 1024, 128, 239)
    check(
        record["bands"] == [n, 3000, 6000]
        and (record["translations"], record["log_columns"]) == (r, k),
        "bands",
    )
    check(
        (record["order"], record["order_binet"], record["young"]) == (6, 20, "1/128")
        and record["bits"] == [2432, 3584, 1152, 768, 1536],
        "parameters",
    )
    if tag != "S37":
        cap = h["cap"]
        check(
            cap["cells"] == 262144
            and 0 < cap["minimum_weight"] <= 2**40
            and sorted((q, s) for q, s, _, _ in cap["ordered_jumps"])
            == sorted((q, s) for q, _ in powers for s in (-1, 1)),
            "new spatial support",
        )
    a = record["accounting"]
    check(
        a["spatial"]["signed_shifts"] == 2 * len(powers)
        and a["spatial"]["polynomial_degree"] == 4 * (192 + r) + 2 * p,
        "spatial",
    )
    u = record["boundary"]
    check(
        (u["head"], u["cut"], u["parity"], u["count"]) == (193, 193, p, 210)
        and a["spatial"]["boundary_entries"] == 210,
        "frontier",
    )
    check(
        [(x["lo"], x["hi"]) for x in a["ledger"]] == [(n, 3000), (3000, 6000)],
        "gap or double debit",
    )
    check(
        all(down(x["pivot"]) > 0 for x in a["ledger"])
        and 0
        < down(a["ledger"][0]["floor"])
        < down(a["ledger"][1]["floor"])
        < down(a["exterior_floor"]),
        "band floor",
    )
    eps = up(a["eps"])
    reserve = down(a["reserve"])
    charge = up(a["error"]) * reserve
    rhs = (eps + up(a["rho"])) ** 2
    check(
        0 < eps < up(a["legacy_eps"])
        and eps < up(a["tail_loss"]) < Q(1, 10**6)
        and reserve == Q(2) ** -30
        and 0 < rhs <= charge <= rhs * (1 + Q(2) ** -730),
        "reserve/error",
    )
    check(up(a["tail_pole"]) == 0 if p == 0 else up(a["tail_pole"]) > 0, "pole")
    ends = [1, 100, 170, 206, 230, last]
    freq = a["frequencies"]
    check(
        [(v["start"], v["end"]) for v in freq["panels"]] == list(zip(ends, ends[1:]))
        and last * WIDTHS[tag] < 386 + p,
        "frequency ledger",
    )
    sq = (
        up(freq["low"])
        + up(freq["high"])
        + sum(up(x["squared"]) for x in freq["panels"])
    )
    check(0 < sq <= eps * eps <= sq * (1 + Q(2) ** -730), "remainder")
    trial = record["proposal"]
    check(
        (trial["rows"], trial["columns"]) == (r + k, n)
        and re.fullmatch("[0-9a-f]{64}", trial["digest"]),
        "linear test",
    )
    if tag == "S37":
        check(
            not any(
                k in record
                for k in ("baseline", "refinement", "first_refinement", "restriction")
            ),
            "original proof",
        )
        check_positive(record["certificate"], tag, p, n, reserve)
        return
    check("baseline" in record, "missing baseline")
    base = record["baseline"]
    check_negative(base, n)

    def verify_attempt(attempt, exponent):
        cert = attempt["certificate"]
        change = attempt["refinement"]
        check(
            (change["first"], change["limit"], change["support_end"], change["order"])
            == (193, n - 20, n, 20),
            "power support",
        )
        sprime = down(change["reserve"])
        check(sprime == Q(2) ** -exponent and sprime < reserve, "new reserve")
        delta = rhs * (1 / sprime - 1 / reserve)
        check(
            delta <= up(change["mixed_increment"]) <= delta * (1 + Q(2) ** -730),
            "new error",
        )
        l, h = interval(change["uniform_power_bound"])
        check(
            l > 0 and l + eps <= up(a["tail_loss"]) <= (h + eps) * (1 + Q(2) ** -730),
            "power loss",
        )
        vector = list(map(int, base["vector"]))
        full = sum(x * x for x in vector)
        head = sum(x * x for x in vector[:193])
        scale = 2 * (reserve - sprime) * Q(full - head, full) - delta * Q(head, full)
        l, h = interval(base["rayleigh"])
        gl, gh = interval(change["power_gain"])
        nl, nh = interval(change["new_rayleigh"])
        check(max(nl, l + gl + scale) <= min(nh, h + gh + scale), "gain balance")
        if cert["status"] == "negative_minorant":
            check_negative(cert, n)
            start = attempt["restriction"]["start"]
            check(start == cert["index"] + 1 and start < n, "restricted subspace")
            check_positive(
                attempt["restriction"]["certificate"], tag, p, n - start, sprime
            )
        else:
            check("restriction" not in attempt, "unnecessary restriction")
            check_positive(cert, tag, p, n, sprime)

    if tag == "post25" and p == 0:
        check("first_refinement" in record, "missing intermediate test")
        first = record["first_refinement"]
        verify_attempt(first, 54)
        verify_attempt(record, 45)
        previous = first["certificate"]
        check_negative(previous, n)
        check(previous["index"] == 0, "last obstruction")
        for key in ("power_gain", "uniform_power_bound"):
            check(
                first["refinement"][key] == record["refinement"][key],
                "changed power recovery",
            )
        v = list(map(int, previous["vector"]))
        ratio = Q(sum(x * x for x in v[:193]), sum(x * x for x in v))
        gain = rhs * (2**54 - 2**45) * ratio - 2 * (Q(2) ** -45 - Q(2) ** -54) * (
            1 - ratio
        )
        lo, hi = interval(previous["rayleigh"])
        nl, nh = interval(record["refinement"]["previous_witness_rayleigh"])
        check(
            0 < nl and max(nl, lo + gain) <= min(nh, hi + gain), "alternative reserve"
        )
    else:
        check("first_refinement" not in record, "duplicate refinement")
        verify_attempt(record, 54)


def check_negative(cert, n):
    v = list(map(int, cert["vector"]))
    i = cert["index"]
    check(
        cert["status"] == "negative_minorant"
        and len(v) == n
        and 0 <= i < n
        and v[i] == 2**384
        and not any(v[:i])
        and interval(cert["rayleigh"])[1] < 0
        and "physical_floor" not in cert,
        "negative witness",
    )


def check_positive(cert, tag, p, n, reserve):
    check(cert["status"] == "positive", "outcome")
    shift = down(cert["shift"])
    check(
        0
        <= up(cert["gram_error"])
        < shift
        == Q(2) ** -EXPS[tag][p]
        == down(cert["physical_floor"])
        <= reserve,
        "Gram test",
    )
    check(re.fullmatch("[0-9a-f]{64}", cert["factor_digest"]), "factor")
    pos = 0
    for row in cert["blocks"]:
        check(
            row["start"] == pos and 0 < row["count"] <= 24 and down(row["minimum"]) > 0,
            "factor coverage",
        )
        pos += row["count"]
    check(pos == n, "incomplete factor")


def summarize(root):
    data = (root / "evidence.json").read_bytes()
    audit = load(data)
    verify_evidence(audit)
    entries = []
    for tag, width in WIDTHS.items():
        cap = None
        for p in (0, 1):
            name = f"{tag}-{p}.json"
            raw = (root / name).read_bytes()
            rec = load(raw)
            verify_sector(rec, tag, p)
            if p == 0:
                cap = rec["head"]["cap"]
            check(rec["head"]["cap"] == cap, "common spatial cap")
            if tag == "S37":
                check(
                    rec["head"]["cap"] == audit["spatial"]["recipe"], "spatial identity"
                )
            c = rec["certificate"]
            entries.append(
                dict(
                    tag=tag,
                    parity=p,
                    width=str(width),
                    file=name,
                    sha256=sha256(raw).hexdigest(),
                    status=c["status"],
                    physical_floor=c.get("physical_floor"),
                    negative_rayleigh=c.get("rayleigh"),
                    certified_tail_start=rec.get("restriction", {}).get("start", 0),
                    restricted_floor=rec.get("restriction", {})
                    .get("certificate", {})
                    .get("physical_floor"),
                )
            )
    largest = max(
        t
        for t in WIDTHS.values()
        if all(x["status"] == "positive" for x in entries if Q(x["width"]) == t)
    )
    return dict(
        stage="M193-S37",
        base_commit=BASE,
        largest_bilateral_half_width=str(largest),
        evidence_sha256=sha256(data).hexdigest(),
        sectors=entries,
        physical_E1050_Q1050_certified=True,
        physical_schur_1050_certified=True,
        **dict.fromkeys(FALSE, False),
    )


if __name__ == "__main__":
    check(
        encoded(summarize(HERE)) == (HERE / "RESULTS.json").read_bytes(),
        "summary mismatch",
    )
    print("Structural checks OK. Use replay193.py for the arithmetic.")
