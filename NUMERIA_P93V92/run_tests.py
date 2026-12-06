#!/usr/bin/env python3
"""Run V92 exact-text and small V88 unit tests; never launches a head computation."""
from __future__ import annotations
import argparse, json, os, re, subprocess, sys
from datetime import datetime, timezone
from pathlib import Path

TESTS = [
    "NUMERIA_P93V92.test_exact_decimal",
    "NUMERIA_P93V92.test_loss_budget",
    "NUMERIA_P93V92.test_prior_diagnosis",
    "NUMERIA_P93V92.test_completed_run",
    "NUMERIA_P93V88.test_gram",
]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    root = Path(__file__).resolve().parents[1]
    records = []
    for optimized in (False, True):
        command = [sys.executable]
        if optimized:
            command.append("-O")
        command += ["-m", "unittest", "-v", *TESTS]
        env = os.environ.copy()
        env["PYTHONPATH"] = str(root) + os.pathsep + env.get("PYTHONPATH", "")
        run = subprocess.run(command, cwd=root, env=env, text=True,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        match = re.search(r"Ran (\d+) tests? in ([0-9.]+)s", run.stdout)
        records.append({
            "mode": "optimized" if optimized else "normal",
            "command": [Path(command[0]).name, *command[1:]],
            "exit_code": run.returncode,
            "status": "passed" if run.returncode == 0 else "failed",
            "test_count": int(match.group(1)) if match else None,
            "reported_seconds": float(match.group(2)) if match else None,
            "output": run.stdout,
        })
    result = {
        "schema": "NUMERIA.P93V92.LIGHT_TESTS.1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "tests": TESTS,
        "heavy_head_or_matrix_recomputation_started": False,
        "mathematical_positivity_certified": False,
        "modes": records,
        "all_passed": all(r["status"] == "passed" for r in records),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k != "modes"}, indent=2))
    for r in records:
        print(f"{r['mode']}: {r['status']} (tests={r['test_count']}, exit={r['exit_code']})")
    return 0 if result["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
