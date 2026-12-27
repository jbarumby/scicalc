"""Exact structural checks for a replay. Arithmetic is checked by regeneration."""

from fractions import Fraction as Q
import json
from pathlib import Path

SCOPES = ("S30_bridge", "full_1050", "L2_certified", "L3_certified", "RH_certified")
CUTS = (192, 600, 3000, 6000)
ENDS = (1, 100, 170, 206, 230, 242)
# Each pair of parities uses the same sequence of spaces.
TRIALS = ((160, 600), (176, 600), (192, 600), (192, 320), (192, 212), (192, 193))
EXPONENTS = ((354, 363, 370, 372, 372, 372), (340, 349, 356, 360, 360, 360))


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def exact(pair):
    m, e = pair
    return int(m) * Q(2) ** e


def down(x):
    v = exact(x["dyadic"])
    require(0 < Q(x["decimal_down"]) <= v, "lower bound")
    return v


def up(x):
    v = exact(x["dyadic"])
    require(0 < v <= Q(x["decimal_up"]), "upper bound")
    return v


def positive(x):
    require(0 < exact(x["lo"]) <= exact(x["hi"]), "interval sign")


def verify(data, p):
    require(p in (0, 1) and data["parity"] == p and data["head"]["p"] == p, "parity")
    require(
        data["flint"] == "0.9.0" and data["target_certified"] is True,
        "version or status",
    )
    require(all(data[k] is False for k in SCOPES), "global scope")
    require(
        data["head_max"] == 192 and data["cuts"] == list(CUTS) and data["order"] == 6,
        "partition",
    )
    require(data["tests"] == [192, 1024] and data["rank"] == 832, "test space")
    h = data["head"]
    require(h["bits"] == 2432 and data["bits"] == [3584, 1152, 768, 3072], "precision")
    require((h["cap"]["cells"], h["cap"]["iterations"]) == (131072, 32), "spatial cap")
    require(h["quad"]["exact_Gauss_Legendre_order"] == 383 + p, "quadrature")
    require(data["overlaps"] == [192**2, 192**2, 192 * 832], "assemblies")
    require(data["y"] == "1/64" and data["inverse_order"] == 20, "parameters")
    a = data["accounting"]
    meta = a["spatial"]
    require(
        (meta["polynomial_degree"], meta["signed_shifts"], meta["boundary_entries"])
        == (4092 + 2 * p, 26, 210),
        "spatial or boundary support",
    )
    require(
        [(x["lo"], x["hi"]) for x in a["ledger"]] == list(zip(CUTS[1:], CUTS[2:])),
        "band ownership",
    )
    floors = []
    for row in a["ledger"]:
        floors.append(down(row["floor"]))
        down(row["pivot"])
        positive(row["raw_trace"])
        positive(row["signed_trace"])
    floors.append(down(a["exterior"]))
    reserve = down(a["reserve"])
    require(
        reserve == Q(2) ** -16 and reserve < floors[0] < floors[1] < floors[2], "floors"
    )
    for k in (
        "residual_translation",
        "residual_tests",
        "residual_mixed_squared",
        "penalty_trace",
    ):
        positive(a[k])
    panels = a["frequencies"]["panels"]
    require(
        [(t["start"], t["end"]) for t in panels] == list(zip(ENDS, ENDS[1:])),
        "frequency partition",
    )
    squared = (
        up(a["frequencies"]["low"])
        + up(a["frequencies"]["high"])
        + sum(up(t["squared"]) for t in panels)
    )
    eps, pole, err = map(up, (a["digamma"], a["pole"], a["error"]))
    require(squared <= eps**2 <= squared * (1 + Q(2) ** -745), "remainder")
    require(
        (eps + pole) ** 2 <= err * reserve <= (eps + pole) ** 2 * (1 + Q(2) ** -745),
        "error debit",
    )
    require([(t["h"], t["J"]) for t in data["trials"]] == list(TRIALS), "progression")
    ob = data["obstruction"]
    require(
        (ob["h"], ob["J"], ob["status"]) == (192, 192, "negative_minorant"),
        "obstruction",
    )
    require(
        exact(ob["rayleigh"]["lo"]) <= exact(ob["rayleigh"]["hi"]) < 0,
        "negative direction",
    )
    vec = list(map(int, ob["integer_direction"]))
    require(len(vec) == 600 and vec[192] == 2**256, "witness shape")
    for i, t in enumerate(data["trials"]):
        require(t["status"] == "pass" and t["gap"] == t["J"] - t["h"] >= 0, "scope")
        delta = down(t["physical"])
        require(delta == Q(2) ** -EXPONENTS[p][i], "shift")
        require(up(t["radius"]) < delta <= reserve, "physical shift or radius")
        start = 0
        for z in t["blocks"]:
            require(
                z["first_coordinate"] == start and 1 <= z["size"] <= 16, "block order"
            )
            down(z["min_Cholesky_diagonal_lower"])
            start += z["size"]
        require(start == t["h"] + 600 - t["J"], "incomplete factorization")


if __name__ == "__main__":
    import sys

    if not sys.argv[1:]:
        raise SystemExit("provide the sector files")
    for arg in sys.argv[1:]:
        path = Path(arg)
        verify(json.loads(path.read_bytes()), int(path.stem.split("-")[-1]))
        print(path, "OK")
