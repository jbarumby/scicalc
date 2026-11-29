"""Shared, exact norm budgets for the five variants of the direct head."""

from copy import deepcopy
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

from NUMERIA_P93V40.assembly import LOCALIZATION, T, WIDTH
from NUMERIA_P93V46_BANDS.bands import check
from NUMERIA_P93V49_DIRECT.direct_budget import run as direct_budget
from NUMERIA_P93V51_CHORDS.local_bounds import run as chord_bounds
from NUMERIA_P93V52_PANELS.panel_budget import run as panel_budget
from NUMERIA_P93V53_KERNEL.tail_kernel import trace_bound


ROOT = Path(__file__).resolve().parents[1]
CUT = 3150
ORDER = 120
CAP = Fraction(1387, 1000)
RATIOS = {0: 87, 4: 87, 8: 86, 16: 84, 32: 83}
RANKS = tuple(RATIOS)


def digest(value):
    raw = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    return sha256(raw).hexdigest()


@lru_cache(maxsize=1)
def plan():
    check(T == 4500 and LOCALIZATION == 600 and WIDTH < CAP, "historic parameters")
    record = deepcopy(next(c for c in direct_budget()["candidates"] if c["outer_split"] == CUT))
    band = record["bands"][-1]
    check((band["left"], band["right"]) == (4250, 4500), "last band")
    denom = Fraction(band["young_weight"]) * Fraction(record["tail_floor"])
    panel = panel_budget()
    check(panel["cut"] == CUT and Fraction(panel["old_g"]) == Fraction(band["g_upper"]),
          "matching concentration reference")
    chord = chord_bounds(ROOT / "NUMERIA_P93V39/deficit_2000000.csv")
    common, merged = [], []
    for number, (p, q) in enumerate(zip(panel["panels"], chord["panels"], strict=True)):
        check((p["left"], p["right"]) == (q["left"], q["right"]), "panel/chord alignment")
        row = {
            "left": q["left"], "right": q["right"],
            "constant": str(Fraction(q["uniform_max"] if number == 0 else q["constant"])),
            "linear": str(Fraction(0 if number == 0 else q["linear"])),
        }
        if number < len(chord["panels"]) - 2:
            row["coefficient"] = str(Fraction(p["effective_g_upper"])/denom)
            common.append(row)
        else:
            row["coefficient"] = "1"
            merged.append(row)
    check([(r["left"], r["right"]) for r in merged] == [(4480, 4496), (4496, 4500)],
          "merged physical panels")
    merged_weight = sum(Fraction(p["internal_weight"]) for p in panel["panels"][-2:])
    check(merged_weight == Fraction(99, 100), "combined Young weight")
    weight = 1/(denom*merged_weight)
    traces = {}
    for rank, q in RATIOS.items():
        trace = trace_bound(CUT+rank, 4480, 4500, Fraction(q, 100))
        traces[str(rank)] = {**trace, "gram_coefficient": str(weight*Fraction(trace["trace_upper"]))}
    full = Fraction(traces["0"]["trace_upper"])
    check(all(full/merged_weight < Fraction(p["effective_g_upper"]) for p in panel["panels"][-2:]),
          "rank-zero comparison with V52")
    band["schur_gram_coefficient_upper"] = "0"
    return {
        "schema": "NUMERIA.P93V55.DIRECT_BUDGET.1",
        "cut": CUT, "low_frequency_cutoff": T, "localization": LOCALIZATION,
        "width_exact": str(WIDTH), "width_cap_exact": str(CAP), "quadrature_order": ORDER,
        "outer": record, "common_panels": common, "merged_panels": merged,
        "merged_weight_exact": str(merged_weight), "explicit_gram_weight_exact": str(weight),
        "ranks": traces,
    }
