"""Check certificate structure and exact endpoint signs. Replay checks the arithmetic."""

import json
import sys
from fractions import Fraction
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def down(record):
    m, e = record["dyadic"]
    value = int(m) * Fraction(2) ** e
    require(0 < Fraction(record["decimal_down"]) <= value, "invalid lower bound")
    return value


def check(data, h, p):
    require(
        (
            data["parity"],
            data["head_max"],
            data["overlaps"],
            data["J"],
            data["FAR"],
            data["flint"],
            data["bits"],
        )
        == (p, h, h * h, 600, 6000, "0.9.0", 1536),
        "model",
    )
    for key in (
        "S30_bridge",
        "full_1050",
        "L2_certified",
        "L3_certified",
        "RH_certified",
    ):
        require(data[key] is False, key)
    b = data["boxes"]
    qs = [5, 7, 3, 11, 13, 2, 17, 19]
    geometries = [(qs, 4, 64, "1/850" if p else "1/1000")]
    if h > 104:
        geometries = [(qs + [4, 8, 9, 16], 6, 144, "1/1000")]
        if h >= 120:
            geometries.append((qs + [4, 8, 9, 16], 12, 288, "1/640"))
        if h == 112:
            geometries.append((qs, 8, 128, "1/2000"))
    require(
        (b["q"], b["side"], b["count"], b["width"]) in geometries
        and b["absorption"] == "matrix",
        "geometry",
    )
    require(data["order"] == 6 and data["spatial_cap"]["cells"] == 131072, "parameters")
    d = down(data["tail_floor"])
    require(d < down(b["far_remaining"]) == down(data["far_floor"]) / 2, "allocation")
    down(b["min_pivot"])
    rows = data["trials"]
    require([r["h"] for r in rows] == list(range(52, h + 1)), "prefix coverage")
    passed = []
    for r in rows:
        if r["status"] == "inconclusive":
            continue
        require(r["status"] == "pass", "status")
        require(down(r["physical"]) <= min(d, down(r["Schur"])), "physical floor")
        start = 0
        for block in r["blocks"]:
            require(
                block["first_coordinate"] == start and 1 <= block["size"] <= 16, "block"
            )
            down(block["min_Cholesky_diagonal_lower"])
            start += block["size"]
        require(start == r["h"], "incomplete factorization")
        passed.append(start)
    require(max(passed) == data["last_pass"], "last prefix")
    complete = len(passed) == len(rows)
    require(data["target_certified"] is complete, "coverage claim")
    fail = data["next_failure"]
    if complete:
        require(fail is None, "unexpected failure")
    elif fail and fail["cause"] == "negative_direction_of_minorant":
        v = fail["dyadic_direction"]
        require(
            len(v) == max(passed) + 1 and int(v[-1][0]) * Fraction(2) ** v[-1][1] == 1,
            "direction",
        )
        lo, hi = (fail["rayleigh"]["Schur_minorant"][k] for k in ("lo", "hi"))
        require(
            int(lo[0]) * Fraction(2) ** lo[1] <= int(hi[0]) * Fraction(2) ** hi[1] < 0,
            "negative witness",
        )
    return complete


if __name__ == "__main__":
    for file in sys.argv[1:]:
        _, dimension, parity = Path(file).stem.split("-")
        ok = check(json.loads(Path(file).read_bytes()), int(dimension), int(parity))
        print(file, "complete" if ok else "partial")
