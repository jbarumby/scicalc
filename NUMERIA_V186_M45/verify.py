"""Check published summaries over exact rationals. Full numerical replay is in reproduce.sh."""

from fractions import Fraction as F
from pathlib import Path
import json


def need(ok, message):
    if not ok:
        raise ValueError(message)


def q(pair):
    m, e = pair
    return int(m) * F(2) ** e


def down(row):
    value = q(row["dyadic"])
    need(0 < F(row["decimal_down"]) <= value, "lower display or sign")
    return value


def bounds(row):
    lo, hi = q(row["lo"]), q(row["hi"])
    need(lo <= hi, "unordered interval")
    return lo, hi


def check(record, p):
    need(
        (p, 600, 6000, 54) == tuple(record[k] for k in ("parity", "J", "FAR", "head_max")), "shape"
    )
    need(
        not any(
            record[k]
            for k in ("S30_bridge", "full_1050", "L2_certified", "L3_certified", "RH_certified")
        ),
        "scope",
    )
    h0, h1 = bounds(record["head_on_M31"])
    b0, b1 = bounds(record["cases"][0]["cross_on_M31"])
    need(0 < h0 <= h1 < b0 and b1 > 0, "M31 failure")
    for case in record["cases"]:
        x0, x1 = bounds(case["cross_on_M31"])
        m0, m1 = bounds(case["margin_on_M31"])
        r0, r1 = bounds(case["decrease_percent_on_M31"])
        need(m0 <= h1 - x0 and m1 >= h0 - x1, "Rayleigh consistency")
        need(r0 <= 100 * (1 - x0 / b1) and r1 >= 100 * (1 - x1 / b0), "ratio consistency")
        if case["order"] >= 2:
            need(m0 > 0 and down(case["min_LDL_pivot"]) > 0, "improved sign")
        for row in case["trials"]:
            if row["status"] == "inconclusive":
                continue
            need(row["status"] == "pass" and down(row["physical"]) <= down(row["Schur"]), "floors")
            n = 0
            for block in row["blocks"]:
                need(block["first_coordinate"] == n and 0 < block["size"] <= 16, "coverage")
                down(block["min_Cholesky_diagonal_lower"])
                n += block["size"]
            need(n == row["h"], "incomplete head")
    last = record["cases"][-1]
    need(last["case"] == "quartic_balanced" and q(last["nu"]) == F(1, 2**32), "balance")
    need([t["h"] for t in last["trials"]] == list(range(44, 55)), "prefix list")
    passed = [t["h"] for t in last["trials"] if t["status"] == "pass"]
    need(record["M31_size"] in passed and 52 in passed, "target")
    # Even when the old adverse direction is repaired, a new one can appear.
    previous = record["cases"][-2]
    old = previous["next_failure"]
    need(old["first_unresolved_prefix_at_zero_shift"] == 53, "control witness")
    head = q(old["rayleigh"]["physical_head"]["lo"])
    debt = q(old["rayleigh"]["cross_majorant"]["hi"])
    residual = q(old["components"]["residue_and_pole"]["hi"])
    a, b = q(previous["nu"]), q(last["nu"])
    # Leave the old residual in the first term for a conservative upper bound.
    repaired = head - debt * (1 + b) / (1 + a) - residual * (1 + 1 / b) / (1 + 1 / a)
    need(repaired > F("5.6e-62"), "previous direction still unresolved")
    if p == 0:
        new = last["next_failure"]
        need(new["first_unresolved_prefix_at_zero_shift"] == 53, "even boundary")
        need(q(new["rayleigh"]["Schur_minorant"]["hi"]) < 0, "negative witness")
        need(new["dyadic_direction"] != old["dyadic_direction"], "same failure")
    else:
        need(54 in passed, "odd boundary")
    print(p, passed)


if __name__ == "__main__":
    for p in (0, 1):
        check(json.loads(Path(__file__).with_name(f"sector-{p}.json").read_bytes()), p)
