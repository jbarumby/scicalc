#!/usr/bin/env python3
"""Audit the pinned successful V91 workflow artifact without recomputing matrices."""
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path

RUN_ID = 47595711254
ARTIFACT_ID = 15965098699
HEAD_SHA = "e5d61ca148e749a4a72038ae8193897ae49d89f9"
PINNED_FILES = {
    "diagnosis.json": "e7dbf8ffa7481b2313beadc03f65ad16679180954d9f3e8b885a245c0227bd27",
    "diagnosis.log": "10f3a67eaea80812cff8eed4fbd3d382f8faeb9368debc8a19f5d86ebbf3c9bf",
    "joint-schur.json": "a134bd9cbcf5a059485a4da5c53439ff619415e30ce0b6f86dc2a7f1d44722a6",
    "ordinary-signed.json": "269ff2dc7925175fe2f6d6963aa2c45576216c8cb35fa0590db83accc2c38dcd",
    "refined-gram.json": "bcd963319eccfc44d6b2b7b75e0fd3978439051927a7a37511213cae86f50054",
    "replay.log": "4949ce92f1e2f20aa02c2004a42db3ba4b503274fdc79b4150051e72b060d2ea",
}
EXPECTED_PREFIXES = (4, 8, 12, 16, 20, 24)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def audit(folder: Path) -> dict:
    for name, expected in PINNED_FILES.items():
        got = _sha256(folder / name)
        if got != expected:
            raise ValueError(f"pinned artifact hash mismatch for {name}: {got}")
    manifest = {}
    for line in (folder / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        manifest[name.lstrip("* ")] = digest
    if manifest != {f"./{name}": digest for name, digest in PINNED_FILES.items()}:
        raise ValueError("artifact manifest does not match pinned file list and hashes")

    joint = json.loads((folder / "joint-schur.json").read_text())
    gram = json.loads((folder / "refined-gram.json").read_text())
    ordinary = json.loads((folder / "ordinary-signed.json").read_text())
    if (joint.get("schema") != "NUMERIA.P93V91.SMALL_JOINT_SCHUR.1"
            or joint.get("bits") != 768 or joint.get("legendre_modes") != 24
            or joint.get("moment_rank") != 12):
        raise ValueError("unexpected joint-Schur schema or dimensions")
    if joint.get("all_small_prefixes_certified") is not False or joint.get("crossing_certified") is not False:
        raise ValueError("archived result flags do not match expected non-certification")
    if len(joint.get("parities", [])) != 2:
        raise ValueError("expected exactly two parity sectors")
    parity_summary = []
    for parity in joint["parities"]:
        rows = sorted(parity["prefixes"], key=lambda row: row["legendre_modes"])
        if tuple(row["legendre_modes"] for row in rows) != EXPECTED_PREFIXES:
            raise ValueError("unexpected tested prefixes")
        if any(row["status"] != "inconclusive_moment_block" for row in rows):
            raise ValueError("unexpected prefix result; inspect before using this auditor")
        gates = [row.get("moment_gate", {}) for row in rows]
        if any(g.get("status") != "inconclusive_congruence" for g in gates):
            raise ValueError("unexpected moment gate status")
        parity_summary.append({
            "parity": parity["parity"],
            "scalar_lower_form_loss_upper_dyadic": parity["lower_form_loss_upper_dyadic"],
            "source_loss_ledger_present": "loss_source_ledger" in parity,
            "prefixes": [{
                "legendre_modes": row["legendre_modes"],
                "joint_status": row["status"],
                "moment_gate_status": row["moment_gate"]["status"],
                "moment_gate_subprefixes": [{
                    "size": sub["size"],
                    "certified": sub["certified"],
                    "row_margin_lower_dyadic": sub.get("row_margin_lower_dyadic"),
                } for sub in row["moment_gate"].get("prefixes", [])],
            } for row in rows],
        })
    if gram.get("schema") != "NUMERIA.P93V88.REFINED_MOMENT_GRAM.1" or gram.get("bits") != 768:
        raise ValueError("unexpected refined Gram schema or precision")
    if gram.get("both_gram_spaces_certified") is not True:
        raise ValueError("the archived Gram-space claim is not present")
    if any(gram.get(key) is not False for key in ("ordinary_debit_full_head_certified", "finite_head_certified", "crossing_certified")):
        raise ValueError("unexpected refined Gram certification flags")
    if (ordinary.get("schema") != "NUMERIA.P93V91.SIGNED_ORDINARY.1"
            or ordinary.get("legendre_modes") != 24 or ordinary.get("moment_rank") != 12
            or ordinary.get("removed_legendre_modes") != 600 or ordinary.get("all_ordinary_cells") != 36990
            or ordinary.get("order") != 12 or ordinary.get("bits") != 768
            or ordinary.get("crossing_certified") is not False):
        raise ValueError("unexpected signed ordinary metadata")

    return {
        "schema": "NUMERIA.P93V92.PINNED_V91_COMPLETED_RUN.1",
        "provenance": {
            "repository": "jbarumby/scicalc",
            "workflow_run_id": RUN_ID,
            "workflow_run_url": f"https://github.com/jbarumby/scicalc/actions/runs/{RUN_ID}",
            "workflow_conclusion": "success",
            "head_sha": HEAD_SHA,
            "artifact_id": ARTIFACT_ID,
            "artifact_file_sha256": PINNED_FILES,
        },
        "joint": {
            "schema": joint["schema"],
            "width_exact": joint["width_exact"],
            "bits": joint["bits"],
            "legendre_modes": joint["legendre_modes"],
            "moment_rank": joint["moment_rank"],
            "parities": parity_summary,
            "all_small_prefixes_certified": False,
            "pilot_200_400_certified": False,
            "crossing_certified": False,
            "global_riemann_hypothesis_certified": False,
        },
        "refined_gram": {
            "both_gram_spaces_certified": True,
            "ordinary_debit_full_head_certified": False,
            "finite_head_certified": False,
            "crossing_certified": False,
        },
        "ordinary_quadrature": {
            "legendre_modes": ordinary["legendre_modes"],
            "moment_rank": ordinary["moment_rank"],
            "removed_legendre_modes": ordinary["removed_legendre_modes"],
            "ordinary_cells": ordinary["all_ordinary_cells"],
            "gauss_legendre_order": ordinary["order"],
            "bits": ordinary["bits"],
            "entry_error_upper_dyadic": ordinary["entry_error_upper_dyadic"],
        },
        "interpretation": {
            "workflow_success_means_execution_completed_not_positivity_certified": True,
            "moment_gate_inconclusive_is_not_proof_of_negative_form": True,
            "archived_v91_has_no_source_loss_breakdown": True,
            "v92_loss_ledger_not_present_in_this_historical_run": True,
            "no_v92_or_pilot_calculation_started_by_this_audit": True,
        },
        "all_pinned_hashes_verified": True,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("artifact_directory", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = audit(args.artifact_directory)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps({
        "schema": result["schema"],
        "hashes_verified": result["all_pinned_hashes_verified"],
        "all_small_prefixes_certified": result["joint"]["all_small_prefixes_certified"],
        "crossing_certified": result["joint"]["crossing_certified"],
        "prefixes_per_parity": len(EXPECTED_PREFIXES),
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
