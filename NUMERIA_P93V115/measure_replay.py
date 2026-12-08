#!/usr/bin/env python3
"""Exact replay of the exceptional measure and the 64-node moment weights."""
from __future__ import annotations

import argparse
import csv
import json
from fractions import Fraction as F
from io import StringIO
from pathlib import Path

from NUMERIA_P93V87.provenance import V86_CSV_SHA, read_table
from NUMERIA_P93V87.localization import HEAVY, HEAVY_SUPPORTS
from NUMERIA_P93V87.refine import DENSITY_SCALE, SUBDIVISIONS, _subcells
from NUMERIA_P93V88 import gram as G
from NUMERIA_P93V91.upgrade import configure
from NUMERIA_P93V89 import exceptional as X


def require(condition, message):
    if not condition:
        raise ValueError(message)


def replay():
    configure()
    require(G.NODES == X.NODES == 64, "the stable_joint path must use 64 nodes per block")
    raw = read_table()
    table = {int(left): int(density) for left, right, density in
             list(csv.reader(StringIO(raw.decode("ascii"))))[1:]}
    width, sources = G.source()
    standard, actual = X._densities(sources)
    rows_out = []
    base_masses = []
    for index, (block, (left, right), source, (mass, weights)) in enumerate(
            zip(HEAVY, HEAVY_SUPPORTS, sources, actual, strict=True)):
        parents = [(j, table[j]) for j in range(left, right)]
        divisions = SUBDIVISIONS * (X.REFINEMENT if index == 0 else 1)
        cells = _subcells(parents, divisions)
        if index == 0:
            old_fine = dict(_subcells(parents, SUBDIVISIONS))
            cells = [(j, min(d, old_fine[j // X.REFINEMENT])) for j, d in cells]
        step = F(1, 16 * divisions)
        density_mass = sum((F(d, DENSITY_SCALE) * step for _, d in cells), F(0))
        parent_mass = F(sum(d for _, d in parents), 16 * DENSITY_SCALE)
        require(all(d >= 0 for _, d in cells), "exceptional density is negative")
        require(density_mass == mass, "replayed measure mass differs from exact moment source")
        require(density_mass <= parent_mass, "refined density exceeds its parent measure")
        require(len(source["nodes"]) == 64 and len(weights) == 64,
                "stable_joint must use one 64-entry zeroth-moment weight vector")
        exact_moments = []
        for k in range(64):
            exact_moments.append(sum((F(d, DENSITY_SCALE)
                * (((j+1)*step-source["mid"])**(k+1)
                   - (j*step-source["mid"])**(k+1)) / (k+1)
                for j, d in cells), F(0)))
        for k in range(64):
            # The zeroth-moment interpolation weights integrate the vector
            # kernel by reproducing the first 64 centered moments.
            nodal_moment = sum((w * (x-source["mid"])**k
                                for w, x in zip(weights, source["nodes"], strict=True)), F(0))
            require(nodal_moment == exact_moments[k],
                    f"moment mismatch for block {block}, degree {k}")
        base_masses.append(parent_mass)
        rows_out.append({
            "block": block,
            "support_exact": [str(F(left, 16)), str(F(right, 16))],
            "refinement_cells": divisions * (right-left),
            "density_step_exact": str(step),
            "density_scale": DENSITY_SCALE,
            "measure_mass_exact": str(density_mass),
            "parent_majorant_mass_exact": str(parent_mass),
            "pointwise_parent_dominance": True,
            "nodes": 64,
            "nodes_exact": [str(x) for x in source["nodes"]],
            "zeroth_moment_weights_exact": [str(x) for x in weights],
            "moment_rows_used_by_stable_joint": 1,
            "moments_reproduced_per_row": 64,
        })
    require(sum((F(x["measure_mass_exact"]) for x in rows_out), F(0))
            == sum((mass for mass, _ in actual), F(0)), "total exceptional mass mismatch")
    return {
        "schema": "NUMERIA.P93V115.EXCEPTIONAL_MEASURE_REPLAY.1",
        "table_sha256": V86_CSV_SHA,
        "width_exact": str(width),
        "eta_exact": str(X.ETA),
        "positive_piecewise_constant_density": True,
        "continuous_measure": "dnu(t)=rho(t)dt on the union of the three heavy supports",
        "node_count_per_block": 64,
        "quadrature_recomputed": False,
        "factorization_repeated": False,
        "blocks": rows_out,
        "total_mass_exact": str(sum((F(x["measure_mass_exact"]) for x in rows_out), F(0))),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = replay()
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
