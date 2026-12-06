#!/usr/bin/env python3
"""Verify and summarize the pinned V91 diagnosis of archived V90 evidence."""
from __future__ import annotations
import argparse, hashlib, json
from collections import defaultdict
from pathlib import Path

RUN_ID = 47595750497
ARTIFACT_ID = 15964144203
SOURCE_V90_SHA256 = "eff01a6e5cbce9ddeb3b3edfec02ab764a6680339a1865c19ba1e0e83517770d"
PINNED_FILES = {
    "diagnosis.json": "e7dbf8ffa7481b2313beadc03f65ad16679180954d9f3e8b885a245c0227bd27",
    "diagnosis.log": "10f3a67eaea80812cff8eed4fbd3d382f8faeb9368debc8a19f5d86ebbf3c9bf",
    "replay.log": "c5cbd07239e9019e0ea8e232be2bcd6ab0267975852ebc87e9b089fc9bf2c2ed",
}
EXPECTED_MODES = (4, 8, 16, 32, 64)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def audit(directory: Path) -> dict:
    for name, expected in PINNED_FILES.items():
        actual = sha256(directory / name)
        if actual != expected:
            raise ValueError(f"pinned artifact hash mismatch for {name}: {actual}")
    record = json.loads((directory / "diagnosis.json").read_text())
    if record.get("schema") != "NUMERIA.P93V91.V90_DIAGNOSIS.1":
        raise ValueError("unexpected diagnosis schema")
    if record.get("source_zip_sha256") != SOURCE_V90_SHA256:
        raise ValueError("diagnosis is not bound to the pinned V90 source archive")
    if record.get("crossing_certified") is not False:
        raise ValueError("diagnosis unexpectedly claims a crossing")
    rows = record.get("rows", [])
    by_parity = defaultdict(list)
    for row in rows:
        by_parity[row["parity"]].append(row)
    if set(by_parity) != {0, 1} or any(tuple(sorted(r["legendre_modes"] for r in v)) != EXPECTED_MODES
                                      for v in by_parity.values()):
        raise ValueError("diagnosis does not cover both parities and expected prefixes")
    losses = {row["scalar_loss_exact"] for row in rows}
    if len(losses) != 1:
        raise ValueError("scalar debit differs across diagnostic rows")
    summaries = []
    for parity in (0, 1):
        entries = sorted(by_parity[parity], key=lambda r: r["legendre_modes"])
        summaries.append({
            "parity": parity,
            "modes": [{
                "legendre_modes": r["legendre_modes"],
                "directed_status": r["joint_directed_gate"]["status"],
                "midpoint_diagnostic": r["midpoint_diagnostic"],
                "midpoint_without_scalar_loss_diagnostic": r["midpoint_without_scalar_loss_diagnostic"],
                "proven_negative": (None if r["joint_directed_gate"].get("rayleigh_check") is None
                                    else r["joint_directed_gate"]["rayleigh_check"]["proven_negative"]),
            } for r in entries],
            "max_entry_radius_upper_dyadic_by_mode": {
                str(r["legendre_modes"]): r["max_entry_radius_upper_dyadic"] for r in entries
            },
        })
    return {
        "schema": "NUMERIA.P93V92.PINNED_PRIOR_DIAGNOSIS.1",
        "provenance": {
            "github_repository": "jbarumby/scicalc",
            "workflow_run_id": RUN_ID,
            "workflow_run_url": f"https://github.com/jbarumby/scicalc/actions/runs/{RUN_ID}",
            "artifact_id": ARTIFACT_ID,
            "artifact_file_sha256": PINNED_FILES,
            "source_v90_archive_sha256": SOURCE_V90_SHA256,
        },
        "scalar_loss_exact": next(iter(losses)),
        "parities": summaries,
        "source_contribution_breakdown": {
            "status": "not_in_archived_diagnosis",
            "reason": "V91 diagnosis records the aggregate scalar loss, not per-source components; the V92 loss ledger records formula summands on the next replay.",
        },
        "interpretation": {
            "midpoint_negative_direction_is_not_proof_of_negative_form": True,
            "midpoint_after_hypothetically_removing_scalar_loss_is_diagnostic_only": True,
            "crossing_23_certified": False,
            "global_riemann_hypothesis_certified": False,
        },
        "all_pinned_hashes_verified": True,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("artifact_directory", type=Path)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    result = audit(args.artifact_directory)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps({"schema": result["schema"], "hashes_verified": True,
                      "crossing_23_certified": False, "modes_per_parity": len(EXPECTED_MODES)}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
