"""Independent consistency checks on stored dyadic endpoints. See reproduce.sh for Arb."""

import json
from pathlib import Path
from fractions import Fraction as Q


def need(ok, why):
    if not ok:
        raise ValueError(why)


def dy(x):
    m, e = x
    return int(m) * Q(2) ** e


def down(x):
    z = dy(x["dyadic"])
    need(0 < Q(x["decimal_down"]) <= z, "display")
    return z


def bounds(r):
    x, y = dy(r["lo"]), dy(r["hi"])
    need(x <= y, "unordered")
    return x, y


def check(rec, p):
    need(
        (p, 600, 6000, 80, 6400, 1024)
        == tuple(rec[k] for k in ["parity", "J", "FAR", "head_max", "overlaps", "bits"]),
        "model",
    )
    need(
        all(
            rec[k] is False
            for k in ["full_1050", "S30_bridge", "L2_certified", "L3_certified", "RH_certified"]
        ),
        "scope",
    )
    c = Q(rec["M45_cap"]["cap"])
    d = down(rec["tail_floor"])
    f = down(rec["far_floor"])
    z = rec["boxes"]
    need(0 < d < down(z["far_remaining"]) == f / 2 and down(z["min_pivot"]) > 0, "floor")
    need(
        z["q"] == [5, 7, 3, 11, 13, 2]
        and z["width"] == "1/1000"
        and z["count"] == 36
        and z["exterior_64ths"] in range(1, 129),
        "boxes",
    )
    lo, hi = bounds(z["penalty"])
    need(lo <= c + 2 * z["exterior_64ths"] * c * c / (64 * f) <= hi, "penalty")
    if not p:
        ref = rec["M45_reference"]
        new = rec["M53_on_M45"]
        h, H = bounds(ref["physical_head"])
        x, X = bounds(ref["cross_majorant"])
        y, Y = bounds(new["cross"])
        m, M = bounds(ref["Schur_minorant"])
        n, N = bounds(new["margin"])
        need(
            0 < y <= Y < h <= H < x <= X
            and m <= H - x
            and h - X <= M < 0
            and 0 < n <= H - y
            and N >= h - Y,
            "direction",
        )
        r, R = bounds(new["reduction_percent"])
        q, B = bounds(ref["needed_percent"])
        need(q <= -100 * m / x and B >= -100 * M / X and B < r, "threshold")
        need(r <= 100 * (1 - y / X) and R >= 100 * (1 - Y / x), "reduction")
    need([t["h"] for t in rec["trials"]] == list(range(52, 81)), "range")
    good = []
    for t in rec["trials"]:
        if t["status"] == "inconclusive":
            continue
        need(t["status"] == "pass" and down(t["physical"]) <= down(t["Schur"]) < d, "Schur")
        n = 0
        for b in t["blocks"]:
            need(
                b["first_coordinate"] == n
                and 0 < b["size"] <= 16
                and down(b["min_Cholesky_diagonal_lower"]) > 0,
                "pivot",
            )
            n += b["size"]
        need(n == t["h"], "dimension")
        good.append(n)
    need(good == list(range(52, rec["last_pass"] + 1)) and 64 in good, "prefixes")
    fail = rec["next_failure"]
    if good[-1] == 80:
        need(fail is None, "limit")
    elif fail["cause"] == "negative_direction_of_minorant":
        v = fail["dyadic_direction"]
        need(
            len(v) == good[-1] + 1
            and dy(v[-1]) == 1
            and bounds(fail["rayleigh"]["Schur_minorant"])[1] < 0,
            "witness",
        )
        lo, hi = zip(*(bounds(z) for z in fail["components"].values()))
        x, y = bounds(fail["rayleigh"]["cross_majorant"])
        need(sum(lo) <= y and sum(hi) >= x, "debits")
    print("OK", p, good[-1])


if __name__ == "__main__":
    for p in [0, 1]:
        check(json.loads(Path(__file__).with_name("sector-%d.json" % p).read_bytes()), p)
