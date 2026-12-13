"""Authenticate the evidence of V186 Actions run 49048256822 without rerunning it."""

from __future__ import annotations

import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import subprocess
from zipfile import ZipFile

from NUMERIA_P93V183.beta import BANDS, BETA_PATH, BETA_SHA, panel_schedule
from NUMERIA_P93V185G.bound_rule import PANELS_SHA, ROWS_SHA, RULE_SHA
from NUMERIA_P93V186.scheduler import (
    BASE, MAX_JSON, SCHEMA, SOURCE_PINS, check_matrix, ordered, plan as schedule, require, unique,
)


RUN = 49048256822
HEAD = "b557fe8b325dfcb70c6486d8b6b570413468deac"
BRANCH = "numeria-p93v186-automated-replay"
WORKFLOW = ".github/workflows/p93v186-automated-replay.yml"
EVALUATOR = "V186-shared-reciprocal-64-blocked-Arb-1"
SOURCE_FILES = (
    "NUMERIA_P93V186/run_batch.py",
    "NUMERIA_P93V185B/recompute_increment.py",
    "NUMERIA_P93V185E/arb_pilot.py",
    "NUMERIA_P93V185G/bound_rule.py",
)
BATCHES = {f"grouped-{i}-{i + 4}": list(range(i, i + 5)) for i in range(167, 187, 5)}
PINS = Path(__file__).with_name(f"run-{RUN}-pins.json")


def digest(raw):
    return sha256(raw).hexdigest()


def load_json(raw):
    return json.loads(raw, object_pairs_hook=unique)


def canonical(value):
    return (json.dumps(value, sort_keys=True, indent=2) + "\n").encode()


def verified_sources(repo):
    sources = {}
    for path in (*SOURCE_FILES, WORKFLOW):
        raw = subprocess.check_output(["git", "-C", str(repo), "show", f"{HEAD}:{path}"])
        sources[path] = digest(raw)
    tags = {**SOURCE_PINS, **{Path(p).name: sources[p] for p in SOURCE_FILES}}
    return sources, digest(json.dumps(tags, sort_keys=True, separators=(",", ":")).encode())


def get_members(fetch, artifact, expected_names):
    raw = fetch(artifact)
    require(len(raw) == artifact["size_in_bytes"] and f"sha256:{digest(raw)}" == artifact["digest"],
            f"wrong transport bytes for artifact {artifact['id']}")
    with ZipFile(BytesIO(raw)) as archive:
        names = archive.namelist()
        require(len(names) == len(expected_names) and set(names) == expected_names,
                f"unexpected ZIP members in {artifact['name']}")
        require(all(member.file_size <= MAX_JSON for member in archive.infolist()),
                f"oversized ZIP member in {artifact['name']}")
        return {name: archive.read(name) for name in sorted(expected_names)}


def ledger_rows(ledger, methodology):
    require(ledger["schema"] == SCHEMA and ledger["baseline_commit"] == BASE
            and ledger["expected_rule_sha256"] == RULE_SHA
            and ledger["methodology_sha256"] == methodology, "ledger source identity")
    require(all(flag is False for flag in ledger["flags"].values()), "unexpected promotion in ledger")
    rows = {row["panel"]: row for row in ledger["panels"]}
    require(len(rows) == len(ledger["panels"]) == 248, "ledger panel membership")
    return rows


def extend(prior, additions):
    rows = []
    for entry in prior["panels"]:
        panel = entry["panel"]
        if panel in additions:
            require(entry["checkpoint"] is None and entry["source_status"] == "pending",
                    f"existing checkpoint replaced for panel {panel}")
            entry = {**entry, "checkpoint": additions[panel]}
        rows.append(entry)
    n = sum(row["checkpoint"] is not None for row in rows)
    return {**prior, "panels": rows, "v186_new_raw_B_D_panels": n,
            "v186_new_raw_B_D_GL_nodes": 144 * n, "v186_new_C_D_comparisons": 0,
            "pending_unassigned_panels": sum(row["source_status"] == "pending"
                                             and row["checkpoint"] is None for row in rows)}


def verify_rule(report):
    rule = report["GL_rule_replay"]
    pins = {"rule_document_sha256": RULE_SHA, "canonical_rows_sha256": ROWS_SHA,
            "canonical_schedule_sha256": PANELS_SHA, "root_count": 144, "panel_count": 349,
            "moments_checked": 288, "fresh_arb_nodes_matched": 144,
            "fresh_arb_weights_matched": 144, "GL144_source_binding": True}
    require(report["GL_rule_archive_check"] is False and all(rule[k] == v for k, v in pins.items()),
            "authenticated GL144 measurement does not bind the archived rule")
    require(Fraction(rule["max_moment_width_exact"]) > 0, "invalid GL144 moment width")
    return rule


def verify_checkpoint(raw, sidecar, panel, row, betas, geometry):
    pin = digest(raw)
    require(sidecar == (pin + "\n").encode(), f"incorrect sidecar for panel {panel}")
    with gzip.GzipFile(fileobj=BytesIO(raw)) as stream:
        body = stream.read(MAX_JSON + 1)
    require(len(body) <= MAX_JSON, f"expanded checkpoint exceeds limit for panel {panel}")
    document = load_json(body)
    lo, hi = geometry[panel]
    band = next(i for i, (a, b) in enumerate(zip(BANDS, BANDS[1:])) if a <= lo < hi <= b)
    interval = [str(lo), str(hi)]
    require(interval == row["interval"] and band == row["band"], f"bad panel geometry in plan: {panel}")
    expected = {"panel": panel, "node_indices": list(range(144)), "backend": "cylindrical", "bits": 768,
                "evaluator_revision": EVALUATOR, "kernel_method": "moments", "block_size": 24,
                **SOURCE_PINS, "rule_source_compatible": True, "source_rule_sha256": RULE_SHA,
                "factor_sha256": None, "interval": interval, "beta_exact": betas[band]}
    require(document["context"] == expected and document["full_panel"] is True and document["C"] == []
            and document["archive_containment_verified"] is False, f"wrong B/D context for panel {panel}")
    for key, dimension in (("B", 612), ("D", 50)):
        matrices = document[key]
        require(len(matrices) == 2, f"bad parity count for {panel}, block {key}")
        for matrix in matrices:
            check_matrix(matrix, dimension)
            if key == "D":
                for i in range(50):
                    for j in range(i):
                        low, high = matrix[i][j]
                        adj_low, adj_high = matrix[j][i]
                        require(ordered(low, adj_high) and ordered(adj_low, high),
                                f"disjoint transpose intervals in D for panel {panel}")
    return {"sha256": pin, "bytes": len(raw), "nodes": 144, "backend": "cylindrical",
            "evaluator_revision": EVALUATOR, "rule_verified_by_runner": True, "original_C_D_comparison": False}


def audit(fetch, *, repo, pins=PINS):
    official = load_json(pins.read_bytes())
    run = official["run"]
    require(run["id"] == RUN and run["head_sha"] == HEAD and run["head_branch"] == BRANCH
            and run["path"] == WORKFLOW and run["run_attempt"] == 1
            and run["status"] == "completed" and run["conclusion"] == "success", "unexpected workflow run")
    jobs = official["jobs"]
    job_names = {"prepare", "plan", "consolidate", *(f"Replay {batch}" for batch in BATCHES)}
    require(len(jobs) == 7 and len({job["id"] for job in jobs}) == 7
            and {job["name"] for job in jobs} == job_names
            and all(job["head_sha"] == HEAD and job["conclusion"] == "success" for job in jobs), "job provenance")

    artifacts = {row["name"]: row for row in official["artifacts"]}
    names = {"v186-prepared-attempt-1", "v186-plan-attempt-1", "v186-state-attempt-1"}
    names.update(f"v186-{kind}-{batch}-attempt-1" for kind in ("batch", "receipt") for batch in BATCHES)
    require(set(artifacts) == names and len(official["artifacts"]) == len({a["id"] for a in artifacts.values()}) == 11,
            "unexpected artifact inventory")
    for artifact in artifacts.values():
        require(artifact["workflow_run"] == {"id": RUN, "head_sha": HEAD, "head_branch": BRANCH,
                                             "repository_id": run["repository_id"],
                                             "head_repository_id": run["repository_id"]}, "artifact origin")

    def read(name, members):
        return get_members(fetch, artifacts[f"v186-{name}-attempt-1"], set(members))

    sources, methodology = verified_sources(repo)
    prepared = read("prepared", ("nodes.json", "refined-gram.json"))
    prepared_members = {p: digest(raw) for p, raw in prepared.items()}
    require(prepared_members == {"refined-gram.json": SOURCE_PINS["gram_sha256"],
                                 "nodes.json": SOURCE_PINS["source_nodes_sha256"]}, "prepared input binding")
    response_path = "NUMERIA_P93V127/evidence/responses.json"
    response = subprocess.check_output(["git", "-C", str(repo), "show", f"{HEAD}:{response_path}"])
    require(digest(response) == SOURCE_PINS["response_sha256"], "archived responses SHA-256")
    archived_beta = BETA_PATH.read_bytes()
    require(digest(archived_beta) == BETA_SHA, "archived beta SHA-256")
    beta = load_json(archived_beta)["coefficients"]
    require([x["j"] for x in beta] == list(range(7)), "wrong beta band sequence")
    betas = [str(Fraction(x["beta_exact_fraction"])) for x in beta]

    planned = read("plan", ("input.json", "matrix.json"))
    prior = load_json(planned["input.json"])
    rows = ledger_rows(prior, methodology)
    require(sorted(p for p, row in rows.items() if row["checkpoint"] is not None) ==
            [p for p in range(144, 167) if p != 150],
            "unexpected prior scope")
    matrix = schedule(prior, batch_size=5, limit=len(BATCHES))
    require(planned["matrix.json"] == canonical(matrix) and matrix["pending_panels"] == 192
            and [(entry["id"], list(map(int, entry["panels"].split(",")))) for entry in matrix["matrix"]["include"]]
            == list(BATCHES.items()), "run plan does not match the 20 requested panels")

    geometry = panel_schedule()
    batches, additions = [], {}
    for batch, panels in BATCHES.items():
        members = {"measurements.json", *(f"panel-{p:03d}.{suffix}" for p in panels for suffix in ("json.gz", "sha256"))}
        payload = read(f"batch-{batch}", members)
        measured = load_json(payload["measurements.json"])
        rule = verify_rule(measured)
        require(measured["schema"] == "NUMERIA.P93V186.SHARED_BATCH.1" and measured["backend"] == "cylindrical"
                and measured["bits"] == 768 and measured["method"] == "moments" and measured["block_size"] == 24
                and measured["panel_indices"] == panels and measured["new_panels"] == 5 and measured["new_GL_nodes"] == 720
                and [x["panel"] for x in measured["panels"]] == panels, "wrong batch measurements")
        batch_rows = {}
        for item in measured["panels"]:
            p = item["panel"]
            stem = f"panel-{p:03d}"
            checked = verify_checkpoint(payload[f"{stem}.json.gz"], payload[f"{stem}.sha256"], p, rows[p], betas, geometry)
            require(p not in additions and item["sha256"] == checked["sha256"]
                    and item["artifact_bytes"] == checked["bytes"] and item["GL_nodes"] == 144
                    and item["reused"] is False and item["archived_C_or_D_compared"] is False
                    and item["full_cylindrical_evaluation"] is True, f"wrong measured checkpoint for panel {p}")
            batch_rows[p] = checked
            additions[p] = checked
        receipt = read(f"receipt-{batch}", ("ledger.json",))["ledger.json"]
        require(receipt == canonical(extend(prior, batch_rows)), f"batch receipt is not the exact ledger extension: {batch}")
        batches.append({"batch": batch, "receipt_sha256": digest(receipt), "GL144_replay_receipt": rule,
                        "measurements_sha256": digest(payload["measurements.json"]),
                        "panels": [{"panel": p, **batch_rows[p]} for p in panels]})

    state = read("state", ("ledger.json", "remaining-plan.json"))
    merged = extend(prior, additions)
    require(state["ledger.json"] == canonical(merged), "consolidated ledger is not the exact 20-panel extension")
    remaining = schedule(merged, batch_size=5)
    require(state["remaining-plan.json"] == canonical(remaining) and remaining["pending_panels"] == 172
            and remaining["total_batches"] == 36, "remaining plan scope")
    return {"schema": "NUMERIA.P93V186F.AUTHENTICATED_RUN.1", "run": run, "jobs": jobs,
            "artifact_count": len(artifacts), "artifacts": list(artifacts.values()),
            "methodology_sha256": methodology, "source_file_sha256": sources,
            "beta_archive_sha256": BETA_SHA, "response_sha256": SOURCE_PINS["response_sha256"],
            "prepared_member_sha256": prepared_members, "plan_input_sha256": digest(planned["input.json"]),
            "plan_matrix_sha256": digest(planned["matrix.json"]), "batches": batches,
            "merged_ledger_sha256": digest(state["ledger.json"]),
            "remaining_plan_sha256": digest(state["remaining-plan.json"]),
            "previous_raw_B_D_panels": prior["v186_new_raw_B_D_panels"],
            "verified_new_raw_B_D_panels": len(additions), "verified_new_GL_nodes": 144 * len(additions),
            "rolling_raw_B_D_panels": merged["v186_new_raw_B_D_panels"],
            "rolling_raw_B_D_GL_nodes": merged["v186_new_raw_B_D_GL_nodes"],
            "pending_unassigned_panels": merged["pending_unassigned_panels"],
            "historical_C_D_comparisons_performed": 0, "GL144_quadrature_recomputed": False,
            "release_flags": merged["flags"]}, state["ledger.json"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archives", type=Path, required=True, help="directory containing the eleven Actions ZIPs named <artifact id>.zip")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--ledger", type=Path)
    parser.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    result, ledger = audit(lambda artifact: (args.archives / f"{artifact['id']}.zip").read_bytes(), repo=args.repo)
    args.output.write_bytes(canonical(result))
    if args.ledger is not None:
        args.ledger.write_bytes(ledger)


if __name__ == "__main__":
    main()
