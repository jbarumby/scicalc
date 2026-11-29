"""Compare ranks against a common assembly and record independent gate costs."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import resource
from time import perf_counter

from flint import arb_mat, ctx

from NUMERIA_P93V40.directional_assembly import assemble_directional_base
from NUMERIA_P93V40.transfer import ball

from .budget import ORDER, RANKS, digest, plan
from .gate import gate
from .model import assemble_head, explicit_columns, merged_chord, select_columns


def write(path, data):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(data, indent=2)+"\n")
    temporary.replace(path)


def _prefix(matrix, n):
    return matrix if matrix.nrows() == n else arb_mat([[matrix[i, j] for j in range(n)]
                                                       for i in range(n)])


def _dyadic_fraction(pair):
    m, e = pair
    return F(int(m))*F(2)**e


def compare(base, data):
    n = base[0].nrows()
    t = perf_counter()
    common, e_common = assemble_head(base, data)
    merged, e_merged = merged_chord(n, data)
    cross = explicit_columns(n)
    weight = ball(data["explicit_gram_weight_exact"])
    shared = perf_counter()-t
    stages, measurements = [], []
    for size in sorted({min(n, 200), n}):
        rows = []
        heads = tuple(_prefix(m, size) for m in common)
        tail_gram = tuple(_prefix(m, size) for m in merged)
        for rank in RANKS:
            t = perf_counter()
            trace = data["ranks"][str(rank)]
            coefficient = ball(trace["gram_coefficient"])
            sectors = []
            for p in (0, 1):
                h = heads[p]-tail_gram[p]*coefficient
                c = select_columns(cross, p, size, rank)
                sectors.append({"parity": p, **gate(h, c, weight)})
            elapsed = perf_counter()-t
            measurements.append({
                "modes": size, "rank": rank, "gate_seconds": round(elapsed, 6),
                "process_peak_rss_kib_cumulative": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            })
            passed = all(x["status"] == "certified" for x in sectors)
            rows.append({"rank": rank, "certified": passed, "sectors": sectors})
            print(f"scan {size} rank {rank}: {[s['status'] for s in sectors]}", flush=True)
        stages.append({"modes": size, "ranks": rows})
    certified = [r for r in stages[-1]["ranks"] if r["certified"]]
    certified.sort(key=lambda r: (min(_dyadic_fraction(s["whole_head_floor_lower_dyadic"])
                                      for s in r["sectors"]), -r["rank"]), reverse=True)
    selection = [row["rank"] for row in certified]
    return {
        "schema": "NUMERIA.P93V55.RANK_COMPARISON.1", "precision_bits": ctx.prec,
        "plan_sha256": digest(data), "quadrature_order": ORDER,
        "common_chord_entry_remainder": str(e_common), "unscaled_merged_remainder": str(e_merged),
        "selection_rule": "maximise the smaller certified absolute head floor; tie uses lower rank",
        "rank_preference": selection, "stages": stages,
    }, {
        "scope": "elapsed time per pair of directed gates; Linux peak RSS is cumulative",
        "shared_assembly_seconds_excluding_base": round(shared, 6), "rows": measurements,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--modes", type=int, choices=(200, 400), default=400)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    with ctx.workprec(512):
        data = plan()
        base, _ = assemble_directional_base(args.modes, ctx.prec, order=ORDER)
        report, timing = compare(base, data)
    write(args.out/"rank_comparison.json", report)
    write(args.out/"rank_comparison_timing.json", timing)


if __name__ == "__main__":
    main()
