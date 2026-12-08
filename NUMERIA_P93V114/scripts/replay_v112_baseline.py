#!/usr/bin/env python3
"""Authenticate the archived V112 factors and saved Arb lower floors."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from v113 import BITS, load_v112_baseline


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("artifact", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    rows = load_v112_baseline(args.artifact)
    report = {
        "schema": "NUMERIA.P93V114.V112_BASELINE_AUTHENTICATION.1",
        "artifact": args.artifact.name,
        "artifact_sha256": next(iter(rows.values()))["artifact_sha256"],
        "source_run": next(iter(rows.values()))["source_run"],
        "source_commit": next(iter(rows.values()))["source_commit"],
        "precision_bits": BITS,
        "quadrature_recomputed": False,
        "factorization_repeated": False,
        "GL_debit_reapplied": False,
        "parities": [],
    }
    for p in (0, 1):
        row = rows[p]
        report["parities"].append({
            "parity": p,
            "dimension": row["dimension"],
            "factor_entries": row["dimension"] * (row["dimension"] + 1) // 2,
            "saved_gamma_lower_dyadic": row["saved_gamma_dyadic"],
            "v113_delta_lower_dyadic": row["delta_dyadic"],
            "source_joint_sha256": row["source_joint_sha256"],
            "archived_arb_congruence_certificate": True,
        })
    encoded = json.dumps(report, indent=2) + "\n"
    if args.out:
        args.out.write_text(encoded)
    print(encoded, end="")


if __name__ == "__main__":
    main()
