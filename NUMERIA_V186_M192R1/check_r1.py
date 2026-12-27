"""Exact accounting and scope checks. Rebuilding the arithmetic needs replay_r1.py."""

from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path

FLAGS = ("S30_bridge", "full_1050", "L2_certified", "L3_certified", "RH_certified")
BASE = "713d8e112d8eb22a35aed4df077e2c526141951f"
EPS = Q(2) ** -730


def check(condition, why):
    if not condition:
        raise ValueError(why)


def read_json(raw):
    def unique(pairs):
        result = dict(pairs)
        check(len(pairs) == len(result), "duplicate JSON key")
        return result

    return json.loads(raw, object_pairs_hook=unique)


def overlap(x, y):
    return max(x[0], y[0]) <= min(x[1], y[1])


def exact(x):
    return int(x[0]) * Q(2) ** x[1]


def up(x):
    v = exact(x["dyadic"])
    check(v <= Q(x["decimal_up"]), "upper endpoint")
    return v


def down(x):
    v = exact(x["dyadic"])
    check(v >= Q(x["decimal_down"]), "lower endpoint")
    return v


def iv(x):
    lo, hi = exact(x["lo"]), exact(x["hi"])
    check(lo <= hi, "interval")
    return lo, hi


def pivots(records, n):
    pos = 0
    for block in records:
        check(
            block["first_coordinate"] == pos and 0 < block["size"] <= 16,
            "pivot partition",
        )
        check(down(block["min_Cholesky_diagonal_lower"]) > 0, "Cholesky pivot")
        pos += block["size"]
    check(pos == n, "incomplete Cholesky")


def check_diag(d, p):
    check((d["index"], d["degree"]) == (192, 384 + p), "coordinate")
    A = d["A"]
    ell = down(A["ell"])
    check(
        ell == Q(2) ** -(372, 360)[p] and 0 < up(A["radius"]) < ell,
        "complementary floor",
    )
    pivots(A["blocks"], 599)
    lower = []
    upper = []
    for key in ("historical_trial", "refined_trial"):
        trial = d[key]
        loss = up(trial["residual_debit_upper"])
        check(loss * ell == up(trial["norm2_squared_upper"]) > 0, "variational error")
        a, b = iv(trial["trial"])
        lo, hi = down(trial["sigma_lower"]), up(trial["sigma_upper"])
        check(lo <= a - loss and hi >= b and hi >= lo, "residual direction")
        lower.append(lo)
        upper.append(hi)
    lo, hi = down(d["sigma_lower"]), up(d["sigma_upper"])
    check(lo == max(lower) and hi == min(upper) and lo <= hi, "Schur intersection")
    a, b = iv(d["c"])
    c, e = iv(d["inverse_quadratic"])
    check(c <= a - hi and e >= b - lo and c > 0, "inverse quadratic")
    status = (
        "positive" if lo > 0 else ("negative_minorant" if hi < 0 else "inconclusive")
    )
    check(d["status"] == status, "Schur sign")
    if hi < 0:
        check(iv(d["rayleigh"])[1] < 0, "Rayleigh sign")
    if lo > 0:
        norm = up(d["inverse_column_norm_upper"])
        floor = down(d["reduced_floor"])
        check(
            norm > 0 and 0 < floor <= ell / 2 and floor * (1 + 2 * norm**2) <= lo,
            "Schur floor",
        )
        full = d["full_cholesky"]
        shift = down(full["ell"])
        check(0 < up(full["radius"]) < shift == min(ell / 16, floor / 2), "full shift")
        check(down(d["physical_floor"]) == min(shift, Q(2) ** -30), "physical floor")
        pivots(full["blocks"], 600)
        check(iv(d["rayleigh"])[0] > 0, "positive trial")
    else:
        check("physical_floor" not in d and "full_cholesky" not in d, "unproved floor")
    return lo, hi


def check_budget(a, p):
    meta = a["spatial"]
    check(
        (meta["boundary_entries"], meta["signed_shifts"], meta["polynomial_degree"])
        == (210, 26, 4224 + 2 * p),
        "projection and boundary",
    )
    check(
        [(x["lo"], x["hi"]) for x in a["ledger"]] == [(600, 3000), (3000, 6000)],
        "band overlap or gap",
    )
    floors = []
    for row in a["ledger"]:
        floors.append(down(row["floor"]))
        check(
            down(row["pivot"]) > 0
            and iv(row["raw_trace"])[0] > 0
            and iv(row["signed_trace"])[0] > 0,
            "band",
        )
    s = down(a["reserve"])
    check(
        s == Q(2) ** -30 and s < floors[0] < floors[1] < down(a["exterior_floor"]),
        "allocation",
    )
    check(
        all(
            iv(a[key])[0] > 0
            for key in [
                "residual_translation",
                "residual_tests",
                "residual_mixed_squared",
            ]
        ),
        "Parseval",
    )
    eps, rho = up(a["eps"]), up(a["rho"])
    check(
        0 < eps < up(a["legacy_eps"])
        and rho > 0
        and eps < up(a["tail_loss"]) < Q(1, 1000000),
        "Binet",
    )
    check(up(a["tail_pole"]) == 0 if p == 0 else up(a["tail_pole"]) > 0, "pole")
    panels = a["frequencies"]["panels"]
    ends = [1, 100, 170, 206, 230, 242]
    check(
        [(item["start"], item["end"]) for item in panels] == list(zip(ends, ends[1:])),
        "frequency support",
    )
    squared = (
        up(a["frequencies"]["low"])
        + up(a["frequencies"]["high"])
        + sum(up(row["squared"]) for row in panels)
    )
    check(0 < squared <= eps**2 <= squared * (1 + EPS), "panels")
    check(
        (eps + rho) ** 2 <= up(a["error"]) * s <= (eps + rho) ** 2 * (1 + EPS),
        "mixed error",
    )


def check_breakdown(obj):
    terms = obj["components"]
    check(
        set(terms)
        == {
            "head",
            "low_cross",
            "low_diagonal_and_sixth",
            "high_inverse",
            "exterior_translation",
            "exterior_log",
            "errors",
        },
        "charges",
    )
    check(
        all(
            iv(terms[k])[1] < 0
            for k in ["high_inverse", "exterior_translation", "exterior_log", "errors"]
        ),
        "charge signs",
    )
    a, b = iv(obj["recovery"])
    check(a > 0, "positive recovery")
    l, r = iv(obj["total"])
    check(
        a + sum(iv(x)[0] for x in terms.values())
        <= l
        <= r
        <= b + sum(iv(x)[1] for x in terms.values()),
        "quadratic balance",
    )


def check_global(obj):
    check(
        obj["base_commit"] == BASE and obj["stage"] == "NUMERIA V186 M192R1-MANDL",
        "origin",
    )
    check(all(obj[k] is False for k in FLAGS), "unsupported global claim")


def verify(obj, p):
    check_global(obj)
    check(
        p in (0, 1)
        and (obj["parity"], obj["degree"], obj["index"]) == (p, 384 + p, 192),
        "mode",
    )
    check((obj["python"], obj["flint"]) == ("3.12", "0.9.0"), "environment")
    old = obj["M192"]
    check(old["head_max"] == old["cut"] == 192, "legacy cut")
    previous = check_diag(old["diagnosis"], p)
    check(
        previous[1] < 0 and iv(old["analysis"]["old_rayleigh"])[1] < 0,
        "historical sign",
    )
    check_breakdown(old["analysis"]["old_direction"])
    check(
        iv(old["analysis"]["low_log_residual"])[0]
        > iv(old["analysis"]["first_mode_projection"])[1]
        > 0,
        "log projection",
    )
    local = obj["local_effects_on_historical_direction"]
    check(
        all(iv(local[k])[0] > 0 for k in ("classical_to_powers", "binet", "reserve"))
        and iv(local["signed_boundary"])[1] < 0,
        "direct changes",
    )
    run = obj["M192R1"]
    check(
        run["head"]["p"] == p
        and run["head"]["bits"] == 2432
        and run["head"]["cap"]["cells"] == 131072
        and run["head"]["quad"]["polynomial_degree"] == 768 + 2 * p
        and run["head"]["quad"]["exact_Gauss_Legendre_order"] == 385 + p,
        "reassembled head",
    )
    check(
        run["tail_start"] == 193 and run["partition"] == [600, 3000, 6000], "tail basis"
    )
    check(
        (run["order"], run["order_binet"], run["rank_angular"]) == (6, 20, 20), "orders"
    )
    check(run["bits"] == [2432, 3584, 1152, 768, 1536, 3072], "precisions")
    check_budget(run["accounting"], p)
    scan = run["scan"]
    check(
        [(x["log"], x["translation"], x["y_power"]) for x in scan["trials"]]
        == [(0, 832, -6), (96, 832, -6), (96, 864, -6)],
        "scan",
    )
    check(
        -20 <= scan["selected"] <= 10
        and iv(scan["angular"])[0] > 0
        and iv(scan["arithmetic"])[0] > 0,
        "Young",
    )
    check(
        [
            (x["label"], x["translations"], x["log_tests"], x["y_power"])
            for x in run["cases"]
        ]
        == [("shifted", 832, 0, -6), ("recovered", 864, 96, scan["selected"])],
        "tested spaces",
    )
    trials = scan["trials"]
    check(trials[0]["change"] is None, "baseline gain")
    for before, after in zip(trials, trials[1:]):
        a, b = iv(before["value"])
        c, d = iv(after["value"])
        gain = iv(after["change"])
        check(gain[0] > 0 and overlap(gain, (c - b, d - a)), "directional gain")
    aa, ab = iv(scan["arithmetic"])
    la, lb = iv(scan["angular"])

    def cost(k):
        y = Q(2) ** k
        return y * aa + la / y, y * ab + lb / y

    best = scan["selected"]
    check(
        all(cost(best)[1] < cost(k)[0] for k in range(-20, 11) if k != best),
        "Young choice",
    )
    f = down(run["accounting"]["exterior_floor"])
    diff = (cost(-6)[0] - cost(best)[1], cost(-6)[1] - cost(best)[0])
    ga, gb = iv(scan["fixed_coefficient_gain"])
    check(ga > 0 and overlap((ga * f, gb * f), diff), "Young improvement")
    first, last = run["cases"]
    check(
        overlap(iv(first["historical_direction"]["total"]), iv(trials[0]["value"])),
        "baseline trial",
    )
    check(
        iv(last["historical_direction"]["total"])[0] >= iv(trials[-1]["value"])[1] + ga,
        "optimized trial",
    )
    passed = False
    for row, change in zip(run["cases"], obj["changes"], strict=True):
        pivots(row["metric"], row["translations"] + row["log_tests"])
        lo, hi = check_diag(row["diagnosis"], p)
        check_breakdown(row["historical_direction"])
        check_breakdown(row["refined_direction"])
        check(
            change["to"] == row["label"]
            and list(map(Q, change["sigma_change"]))
            == [lo - previous[1], hi - previous[0]],
            "gain",
        )
        previous = lo, hi
        nums = list(map(int, row["integer_direction"]))
        check(len(nums) == 600 and nums[192] == 2**256, "witness")
        if hi < 0:
            check(iv(row["integer_rayleigh"])[1] < 0, "integer witness sign")
        if lo > 0:
            check(iv(row["integer_rayleigh"])[0] > 0, "integer positive sign")
            check(
                iv(row["refined_direction"]["norm_squared"])[0] - 1
                <= up(row["diagnosis"]["inverse_column_norm_upper"]) ** 2,
                "column norm",
            )
        for name in ("historical", "refined"):
            check(
                overlap(
                    iv(row[name + "_direction"]["total"]),
                    iv(row["diagnosis"][name + "_trial"]["trial"]),
                ),
                "trial balance",
            )
        passed |= lo > 0
    check(obj["target_certified"] is passed, "target")


def verify_audit(a):
    check(
        a["bits"] == 768 and a["order"] == 20 and a["eta_terms"] == 192,
        "audit parameters",
    )
    check([x["k"] for x in a["moments"]] == list(range(1, 23)), "moments")
    for x in a["moments"]:
        q = Q(x["moment"])
        check(
            q == abs(Q(x["bernoulli"])) / (4 * x["k"])
            and exact(x["gamma_zeta_lo"]) <= q <= exact(x["gamma_zeta_hi"]),
            "moment interval",
        )
    check(
        len(a["coefficients"]) == 20 and Q(a["coefficients"][0]) == Q(-1, 24),
        "expansion",
    )
    check(
        sum(map(Q, a["improved_parts"].values()))
        == Q(a["improved"])
        == Q(a["old"]) * Q(a["ratio"])
        and 0 < Q(a["ratio"]) < 1,
        "remainder ratio",
    )
    check(
        [(x["head"], x["cut"], x["parity"], x["count"]) for x in a["boundary"]]
        == [
            (h, j, p, n)
            for h, j, n in [(192, 192, 210), (192, 193, 190), (193, 193, 210)]
            for p in (0, 1)
        ],
        "boundary",
    )


def verify_files(root):
    result = read_json((root / "RESULTS.json").read_bytes())
    check_global(result)
    verify_audit(result["binet"])
    check(
        (result["scope"], result["head"], result["tail_start"], result["index"])
        == ("S37", 193, 193, 192),
        "scope",
    )
    check(len(result["sectors"]) == 2, "sectors")
    for p, item in enumerate(result["sectors"]):
        payload = (root / f"sector-{p}.json").read_bytes()
        obj = read_json(payload)
        verify(obj, p)
        check(
            item["parity"] == p
            and item["degree"] == 384 + p
            and item["target_certified"] is obj["target_certified"]
            and item["sha256"] == hashlib.sha256(payload).hexdigest(),
            "sector binding",
        )
        for key, src in zip(
            ("M192", "shifted", "recovered"),
            [obj["M192"], *obj["M192R1"]["cases"]],
            strict=True,
        ):
            check(
                item[key]
                == {
                    k: src["diagnosis"][k]
                    for k in [
                        "sigma_lower",
                        "sigma_upper",
                        "sigma_display",
                        "status",
                        "physical_floor",
                    ]
                    if k in src["diagnosis"]
                },
                "report mismatch",
            )
    check(
        result["target_certified"]
        is all(i["target_certified"] for i in result["sectors"]),
        "result",
    )


if __name__ == "__main__":
    verify_files(Path(__file__).resolve().parent)
    print("R1 structural checks OK")
