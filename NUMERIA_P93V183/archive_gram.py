"""Replay the V127 Cholesky containment from the authenticated V97 Gram."""

import argparse
import json
from pathlib import Path

from flint import arb, arb_mat, ctx

from .audit import REPO, file_hash

GRAM_SHA = "04ed6e3d3e7c5cc0d7b149da798657372130f13bf0ae9b2770ad03152e22e68a"
PANEL_SHA = "3ed46bca4b05caa5f3c9c728f4eab64da22d5fb0e3ce8dec0fca6b1b25920670"
PANEL_PATH = REPO / "NUMERIA_P93V127/evidence/blocks_bd.json"


def endpoint(pair):
    mantissa, exp = pair
    return arb((int(mantissa), exp))


def confirm_gram(path):
    if file_hash(path) != GRAM_SHA or file_hash(PANEL_PATH) != PANEL_SHA:
        raise ValueError("source SHA-256 mismatch")
    gram = json.loads(path.read_text(encoding="utf-8"))
    recovery = json.loads(PANEL_PATH.read_text(encoding="utf-8"))["metric_recovery"]
    counts = []
    with ctx.workprec(768):
        for parity in (0, 1):
            sector = gram["parities"][parity]
            projected = next(record for record in sector["projected"]
                             if record["removed_legendre_modes"] == 600)
            entries = projected["gram_intervals"]
            archived = recovery[str(parity)]["L"]
            cholesky = arb_mat(12, 12)
            checked = 0
            for i in range(12):
                for j in range(i + 1):
                    lower, upper = map(endpoint, entries[i][j])
                    residual = lower.union(upper) - sum(
                        (cholesky[i, k] * cholesky[j, k] for k in range(j)), arb(0)
                    )
                    if i == j:
                        if not residual > 0:
                            raise ArithmeticError(f"V97 Gram Cholesky pivot inconclusive: {parity}, {i}")
                        value = residual.sqrt()
                    else:
                        value = residual / cholesky[j, j]
                    cholesky[i, j] = value
                    low, high = (arb((int(n), -768)) for n in archived[i][j])
                    if not (low <= value.lower() and value.upper() <= high):
                        raise ArithmeticError(f"V127 recovered Cholesky excludes replay at {parity}, {i}, {j}")
                    checked += 1
            counts.append({"parity": parity, "positive_pivots": 12, "contained_entries": checked})
    return {
        "archive_source_commit": "f0be347e9bf33ce37e1e094308253d61df189557",
        "archive_run": 47713210317,
        "archive_artifact": 16018465470,
        "gram_sha256": GRAM_SHA,
        "v127_panel_sha256": PANEL_SHA,
        "arb_bits": 768,
        "checks": counts,
        "v182_matrix_binding_verified": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refined-gram", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(confirm_gram(args.refined_gram), indent=2, sort_keys=True) + "\n",
                           encoding="utf-8")


if __name__ == "__main__":
    main()
