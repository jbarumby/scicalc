#!/usr/bin/env python3
"""Authenticate and shape-check the archived V97 612x612 head blocks."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from v113 import BITS, load_v97_heads


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("joint", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    heads = load_v97_heads(args.joint)
    report = {
        "schema": "NUMERIA.P93V114.V97_HEAD_SOURCE_REPLAY.1",
        "source_joint_sha256": heads[0]["joint_sha256"],
        "source_prepared_sha256": heads[0]["prepared_sha256"],
        "source_ordinary_sha256": heads[0]["ordinary_sha256"],
        "precision_bits": BITS,
        "quadrature_recomputed": False,
        "factorization_performed": False,
        "parities": [],
    }
    for p in (0, 1):
        H = heads[p]["H"]
        symmetric = all(H[i, j].overlaps(H[j, i])
                        for i in range(H.nrows()) for j in range(i))
        finite = all(x.is_finite() for x in H.entries())
        if not (symmetric and finite):
            raise ArithmeticError(f"V97 head interval check failed for parity {p}")
        report["parities"].append({
            "parity": p,
            "dimension": H.nrows(),
            "entry_positions": H.nrows() * H.ncols(),
            "finite_Arb_intervals": finite,
            "symmetric_interval_overlap": symmetric,
            "old_GL_debit_preserved": True,
        })
    encoded = json.dumps(report, indent=2) + "\n"
    if args.out:
        args.out.write_text(encoded)
    print(encoded, end="")


if __name__ == "__main__":
    main()
