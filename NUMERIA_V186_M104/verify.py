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
    value = int(m) * Fraction(2)**e
    require(0 < Fraction(record["decimal_down"]) <= value, "invalid lower bound")
    return value


def check(data, h, p):
    require((data["parity"], data["head_max"], data["overlaps"], data["J"],
             data["FAR"], data["flint"], data["bits"]) ==
            (p, h, h*h, 600, 6000, "0.9.0", 1536), "model")
    for key in ("S30_bridge", "full_1050", "L2_certified", "L3_certified", "RH_certified"):
        require(data[key] is False, key)
    b = data["boxes"]
    require((b["q"], b["side"], b["count"], b["width"], b["absorption"]) ==
            ([5, 7, 3, 11, 13, 2, 17, 19], 4, 64, "1/1000", "matrix"), "geometry")
    d = down(data["tail_floor"])
    require(d < down(b["far_remaining"]) == down(data["far_floor"])/2, "allocation")
    down(b["min_pivot"])
    rows = data["trials"]
    require([r["h"] for r in rows] == list(range(52, h+1)), "prefix coverage")
    passed = []
    for r in rows:
        if r["status"] == "inconclusive":
            continue
        require(r["status"] == "pass", "status")
        require(down(r["physical"]) <= min(d, down(r["Schur"])), "physical floor")
        start = 0
        for block in r["blocks"]:
            require(block["first_coordinate"] == start and 1 <= block["size"] <= 16, "block")
            down(block["min_Cholesky_diagonal_lower"])
            start += block["size"]
        require(start == r["h"], "incomplete factorization")
        passed.append(start)
    require(max(passed) == data["last_pass"], "last prefix")
    complete = len(passed) == len(rows)
    require(data["target_certified"] is complete, "coverage claim")
    return complete


if __name__ == "__main__":
    for file in sys.argv[1:]:
        _, dimension, parity = Path(file).stem.split("-")
        ok = check(json.loads(Path(file).read_bytes()), int(dimension), int(parity))
        print(file, "complete" if ok else "partial")
