"""Structural checks only. audit_r4.py --mode matrix performs the arithmetic."""

from pathlib import Path
import json
from verify import require, down


def check(data, p):
    require(
        data["parity"] == p and data["bits"] == 2048 and data["flint"] == "0.9.0",
        "engine",
    )
    require(
        data["head_max"] == 104 and data["cuts"] == [600, 8000, 12000, 16000, 24000],
        "bands",
    )
    require(
        data["centers"] == [5, 7, 3, 11, 13, 2, 17, 19] and data["rank"] == 64,
        "columns",
    )
    require(
        data["cap"]["cells"] == (524288, 262144)[p] and data["cap"]["iterations"] == 32,
        "cap",
    )
    for k in (
        "L2_certified",
        "L3_certified",
        "RH_certified",
        "S30_bridge",
        "full_1050",
    ):
        require(data[k] is False, k)
    d = down(data["tail_floor"])
    require(
        data["payment"] == "3/4" and down(data["residual_floor"]) / 4 > d, "allocation"
    )
    require(
        [c["den"] for c in data["cases"]] == ([1000, 850] if p else [1000]), "widths"
    )
    complete = False
    for case in data["cases"]:
        require(len(case["pivots"]) == 4, "band coverage")
        for pivot in case["pivots"]:
            down(pivot)
        require(
            0 < case["scalar_units"] < 65536
            and int(case["residual_trace"]["lo"][0]) > 0,
            "comparison",
        )
        trials = case["trials"]
        require([t["h"] for t in trials] == [103, 104], "prefixes")
        for t in trials:
            if t["status"] == "inconclusive":
                require(
                    p == 1 and case["den"] == 1000 and t["h"] == 104,
                    "unexpected failure",
                )
                continue
            require(
                t["status"] == "pass"
                and down(t["physical"]) <= min(d, down(t["Schur"])),
                "floor",
            )
            start = 0
            for block in t["blocks"]:
                require(
                    block["first_coordinate"] == start and 1 <= block["size"] <= 16,
                    "block",
                )
                down(block["min_Cholesky_diagonal_lower"])
                start += block["size"]
            require(start == t["h"], "incomplete Cholesky")
        complete |= all(t["status"] == "pass" for t in trials)
    require(complete and data["target_certified"] is True, "coverage")


if __name__ == "__main__":
    for p in (1, 0):
        check(json.loads(Path(__file__).with_name(f"r5-{p}.json").read_bytes()), p)
        print("R5", p, "OK")
