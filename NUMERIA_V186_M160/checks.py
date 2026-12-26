"""Exact rational consistency checks. Full numerical verification requires run.py."""

from fractions import Fraction as Q
import json
from pathlib import Path
from model import CONFIGS, CENTERS, SCOPES


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def exact(pair):
    m, e = pair
    return int(m) * Q(2) ** e


def down(x):
    v = exact(x["dyadic"])
    require(0 < Q(x["decimal_down"]) <= v, "invalid lower bound")
    return v


def upper(x):
    v = exact(x["dyadic"])
    require(0 <= v <= Q(x["decimal_up"]), "invalid upper bound")
    return v


def positive(x):
    require(0 < exact(x["lo"]) <= exact(x["hi"]), "interval sign")


def verify(data, target, p):
    side, den, cuts, share = CONFIGS[target]
    require(all(data[key] is False for key in SCOPES), "scope")
    require(data["target_certified"] is True, "unresolved")
    head = data["head"]
    require(
        (data["target"], data["parity"], head["p"], data["flint"])
        == (target, p, p, "0.9.0"),
        "sector",
    )
    require(
        (head["bits"], data["contact_bits"], data["work_bits"], data["cholesky_bits"])
        == (1920, 1152, 768, 3072),
        "precision",
    )
    require(
        data["head_max"] == 160 and data["overlaps"] == 160**2 and data["order"] == 6,
        "assembly",
    )
    require((head["cap"]["cells"], head["cap"]["iterations"]) == (131072, 32), "cap")
    require(head["quad"]["exact_Gauss_Legendre_order"] == 319 + p, "quadrature")
    require(
        data["centers"] == list(CENTERS)
        and (data["side"], data["width"], data["rank"])
        == (side, f"1/{den}", 2 * side * len(CENTERS)),
        "columns",
    )
    require((data["nu"], data["y"]) == ("2^-32", "1/64"), "Young parameters")
    a = data["accounting"]
    require(
        data["cuts"] == list(cuts)
        and [(b["lo"], b["hi"]) for b in a["ledger"]] == list(zip(cuts, cuts[1:])),
        "band ownership",
    )
    d = down(a["tail"])
    floors = []
    for band in a["ledger"]:
        floors.append(down(band["floor"]))
        down(band["pivot"])
        positive(band["raw_trace"])
        positive(band["signed_trace"])
    f, kept = down(a["floor"]), down(a["kept"])
    require(
        d == floors[0] and all(x < y for x, y in zip(floors, floors[1:] + [f])),
        "tail floors",
    )
    require(
        Q(a["payment"]) == share
        and kept > d
        and 0 <= f * (1 - share) - kept <= f * Q(2) ** -755,
        "exterior allocation",
    )
    for key in ("metric_trace", "residual_translation", "residual_boxes"):
        positive(a[key])
    upper(a["error"])
    require([t["h"] for t in data["trials"]] == [target - 16, target], "progression")
    for t in data["trials"]:
        require(t["status"] == "pass", "failed positivity test")
        require(down(t["physical"]) <= min(down(t["Schur"]), d), "physical lower bound")
        upper(t["radius"])
        start = 0
        for b in t["blocks"]:
            require(
                b["first_coordinate"] == start and 1 <= b["size"] <= 16, "block order"
            )
            down(b["min_Cholesky_diagonal_lower"])
            start += b["size"]
        require(start == t["h"], "incomplete factorization")


if __name__ == "__main__":
    import sys

    for arg in sys.argv[1:]:
        path = Path(arg)
        _, target, p = path.stem.split("-")
        verify(json.loads(path.read_bytes()), int(target), int(p))
        print(path, "OK")
