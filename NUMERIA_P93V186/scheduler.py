"""Plan and consolidate the V186 replay without promoting numerical evidence."""

import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re

from NUMERIA_P93V183.audit import file_hash, reconstruct_partition, report_chain
from NUMERIA_P93V183.beta import BANDS, panel_schedule
from NUMERIA_P93V185B.chain import V142_PANELS, check_report_coverage

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
BASE = "fff43054783cadbe2b45eeb1b97caea8d4568a3a"
REFERENCE = ("185H", "185I", "185K", "185L", "185M")
PRIOR = tuple(range(110, 139))
LEASE = tuple(range(139, 144))
SOURCE_PINS = {
    "gram_sha256": "04ed6e3d3e7c5cc0d7b149da798657372130f13bf0ae9b2770ad03152e22e68a",
    "source_nodes_sha256": "1733f156e8f2c684d1304e81fc59d3e852f02ccb6236603ae5059121504cdc9a",
    "response_sha256": "ec6f16a2fe776173daa93d74bf4a0b6847877cbb9a758a66c719f7537a90bda3",
}
GL144_SHA = "492462a3d23b48aa0383b8cbdebe26de2a1eb482b15f738b81c8aaf18be18fd5"
FLAGS = (
    "historical_additions_replayed", "checkpoint_payloads_replayed",
    "independent_enriched_integrand_replayed", "GL144_source_binding",
    "analytic_budget_certified", "head_identity_certified",
    "finite_matrix_even_certified", "finite_matrix_odd_certified",
    "head650_release", "crossing_certified", "RH_certified",
)
HEX = re.compile(r"[a-f0-9]{64}")
CHECKPOINT = re.compile(r"panel-([0-9]{3})[.]json[.]gz")
SCHEMA = "NUMERIA.P93V186.PANELS.1"
MAX_JSON = 64 << 20


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def unique(pairs):
    result = {}
    for k, v in pairs:
        require(k not in result, f"duplicate JSON key {k}")
        result[k] = v
    return result


def read_json(path):
    return json.loads(path.read_bytes(), object_pairs_hook=unique)


def atomic_json(path, record):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name+".tmp")
    tmp.write_text(json.dumps(record, indent=2, sort_keys=True)+"\n", encoding="utf-8")
    tmp.replace(path)


def identity():
    """Fingerprint numerical input code, independent of reports and test edits."""
    files = [
        HERE/"run_batch.py",
        ROOT/"NUMERIA_P93V185B/recompute_increment.py",
        ROOT/"NUMERIA_P93V185E/arb_pilot.py",
        ROOT/"NUMERIA_P93V185G/bound_rule.py",
    ]
    tags = {k: v for k, v in SOURCE_PINS.items()}
    for path in files:
        tags[path.name] = file_hash(path)
    return sha256(json.dumps(tags, sort_keys=True, separators=(",",":")).encode()).hexdigest()


def bootstrap(root=ROOT):
    historic = check_report_coverage(root)
    chain = report_chain(root)
    require(len(historic) == 40 and len(chain) == 39, "historical public report data")
    sources = {f"V{v}": file_hash(root / f"NUMERIA_P93V{v}/README.md") for v in REFERENCE}
    groups = {p: r["version"] for r in historic for p in r["panels"]}
    partition = reconstruct_partition()
    expected = set(partition["assembled_reported"])
    require(set(PRIOR).isdisjoint(LEASE) and set(PRIOR+LEASE) <= expected, "seed coverage")
    require(set(groups) | set(V142_PANELS) == expected and not set(V142_PANELS) & set(groups),
            "history membership")
    ci = read_json(HERE/"v185m-ci.json")
    require(ci["run"] == 49022361997 and ci["commit"] == "8834958681a3b2769c0e7f650b65e7fbe24c2c2a"
            and ci["conclusion"] == "success" and [x["panel"] for x in ci["panels"]] == list(LEASE)
            and all(HEX.fullmatch(x["transport_sha256"]) and x["bytes"] > 0 for x in ci["panels"]),
            "V185-M raw checkpoint reference")
    grid = panel_schedule()
    rows = []
    for panel in sorted(expected):
        lo, hi = grid[panel]
        band = next(j for j, (a, b) in enumerate(zip(BANDS,BANDS[1:])) if a <= lo < hi <= b)
        status = ("reported_compared_V185" if panel in PRIOR else
                  "V185M_CI_raw_B_D_awaiting_comparison" if panel in LEASE else "pending")
        rows.append({"panel": panel, "historical_stage": groups.get(panel, 142),
                     "phase": "V142_initial" if panel in V142_PANELS else "grouped",
                     "interval": [str(lo), str(hi)], "band": band,
                     "source_status": status, "checkpoint": None})
    return {
        "schema": SCHEMA, "baseline_commit": BASE, "reference_report_sha256": sources,
        "v185_reported_history": {"historical_additions": 40, "replayed_group_payloads": 150,
                                  "compared_panels": len(PRIOR), "compared_GL_nodes": 144*len(PRIOR)},
        "prior_raw_B_D_run": ci,
        "expected_rule_sha256": GL144_SHA, "historical_public_sum_links": len(chain),
        "panels": rows, "flags": dict.fromkeys(FLAGS, False),
    }


def read_endpoint(record):
    require(isinstance(record, list) and len(record) == 2, "dyadic pair")
    m, e = record
    require(type(m) is str and len(m) <= 300 and type(e) is int and abs(e) <= 100_000,
            "bounded dyadic endpoint")
    i = int(m)
    require(str(i) == m, "canonical mantissa")
    return i, e


def ordered(lo, hi):
    a, e = read_endpoint(lo)
    b, f = read_endpoint(hi)
    base = min(e,f)
    return a << (e-base) <= b << (f-base)


def check_matrix(matrix, height):
    require(len(matrix) == height and all(len(row) == 50 for row in matrix), "checkpoint block shape")
    for row in matrix:
        for pair in row:
            require(isinstance(pair, list) and len(pair) == 2 and ordered(*pair),
                    "reversed or malformed checkpoint dyadic interval")


def check_checkpoint(path, expectation):
    stem = path.name.removesuffix(".json.gz")
    pinpath = path.with_name(stem+".sha256")
    pin = pinpath.read_text(encoding="ascii").strip()
    require(HEX.fullmatch(pin) and file_hash(path) == pin, "checkpoint SHA-256")
    with gzip.open(path, "rb") as archive:
        content = archive.read(MAX_JSON+1)
    require(len(content) <= MAX_JSON, "checkpoint exceeds admitted JSON byte size")
    record = json.loads(content, object_pairs_hook=unique)
    c = record["context"]
    require(c["panel"] == expectation["panel"] and c["interval"] == expectation["interval"],
            "checkpoint panel or interval mismatch")
    require(c["node_indices"] == list(range(144)) and record.get("full_panel") is True,
            "incomplete GL nodes")
    require(c["backend"] == "cylindrical" and c["bits"] == 768 and c["rule_source_compatible"] is True
            and all(c[k] == pin for k, pin in SOURCE_PINS.items()), "wrong math source or numerical method")
    require(c.get("factor_sha256") is None and not record.get("C")
            and record.get("archive_containment_verified") is False,
            "this plan admits raw B/D checkpoints only")
    revision = c["evaluator_revision"]
    require(type(revision) is str and 0 < len(revision) <= 80, "method identifier")
    for key, height in (("B",612), ("D",50)):
        blocks = record[key]
        require(len(blocks) == 2, "checkpoint parity count")
        for block in blocks:
            check_matrix(block,height)
    return {"sha256": pin, "bytes": path.stat().st_size, "nodes": 144, "backend": c["backend"],
            "evaluator_revision": revision, "rule_verified_by_runner": True,
            "original_C_D_comparison": False}


def combine(records, panel, check):
    if panel in records:
        require(records[panel] == check, f"conflicting checkpoints for {panel}")
    else:
        records[panel] = check


def prior_checkpoints(previous, current_id, panel_map):
    if previous is None:
        return {}
    raw = read_json(previous)
    require(raw.get("schema") == SCHEMA and raw.get("baseline_commit") == BASE
            and raw.get("methodology_sha256") == current_id, "incompatible previous ledger")
    require([entry["panel"] for entry in raw["panels"]] == list(panel_map), "previous coverage")
    result = {}
    for entry in raw["panels"]:
        expected = panel_map[entry["panel"]]
        require(all(entry[k] == expected[k] for k in expected if k != "checkpoint"), "previous source context")
        rec = entry["checkpoint"]
        if rec is not None:
            require(HEX.fullmatch(rec["sha256"]) and type(rec["bytes"]) is int and rec["bytes"] > 0
                    and rec["nodes"] == 144 and rec["backend"] == "cylindrical"
                    and rec["rule_verified_by_runner"] is True and rec["original_C_D_comparison"] is False,
                    "malformed previous checkpoint reference")
            combine(result, entry["panel"], rec)
    return result


def collect(checkpoints=(), previous=None, root=ROOT, *, allow_incomplete=False):
    record = bootstrap(root)
    context_hash = identity()
    rows = {p["panel"]: p for p in record["panels"]}
    admitted = prior_checkpoints(previous, context_hash, rows)
    for store in checkpoints:
        require(store.is_dir(), "checkpoint directory does not exist")
        for p in sorted(store.rglob("panel-*.json.gz")):
            match = CHECKPOINT.fullmatch(p.name)
            require(match is not None and int(match[1]) in rows, f"unexpected checkpoint: {p.name}")
            panel = int(match[1])
            require(rows[panel]["source_status"] == "pending", f"panel {panel} belongs to prior work")
            if allow_incomplete and not p.with_name(p.name.removesuffix(".json.gz")+".sha256").exists():
                continue
            combine(admitted, panel, check_checkpoint(p, rows[panel]))
    for panel, checkpoint in admitted.items():
        require(rows[panel]["source_status"] == "pending", f"panel {panel} belongs to previous work")
        rows[panel]["checkpoint"] = checkpoint
    record["methodology_sha256"] = context_hash
    record["v186_new_raw_B_D_panels"] = len(admitted)
    record["v186_new_raw_B_D_GL_nodes"] = 144*len(admitted)
    record["v186_new_C_D_comparisons"] = 0
    record["pending_unassigned_panels"] = sum(
        p["source_status"] == "pending" and p["checkpoint"] is None for p in rows.values()
    )
    return record


def plan(ledger, batch_size, limit=0):
    require(1 <= batch_size <= 20 and limit >= 0, "batch bounds")
    pending = [r for r in ledger["panels"] if r["source_status"] == "pending" and r["checkpoint"] is None]
    batches = []
    for phase in ("grouped", "V142_initial"):
        panels = [r["panel"] for r in pending if r["phase"] == phase]
        for start in range(0,len(panels),batch_size):
            ids = panels[start:start+batch_size]
            batches.append({"id": f"{phase}-{ids[0]:03d}-{ids[-1]:03d}",
                            "panels": ",".join(map(str,ids)), "phase": phase})
    return {"schema": "NUMERIA.P93V186.PLAN.1", "methodology_sha256": ledger["methodology_sha256"],
            "pending_panels": len(pending), "total_batches": len(batches),
            "matrix": {"include": batches[:limit] if limit else batches}}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("command", choices=("plan","collect","baseline"))
    cli.add_argument("--out", required=True, type=Path)
    cli.add_argument("--checkpoints", action="append", default=[], type=Path)
    cli.add_argument("--allow-incomplete", action="store_true")
    cli.add_argument("--previous", type=Path)
    cli.add_argument("--batch-size", type=int, default=5)
    cli.add_argument("--limit-batches", type=int, default=0)
    args = cli.parse_args()
    if args.command == "baseline":
        record = bootstrap()
    else:
        record = collect(args.checkpoints, args.previous, allow_incomplete=args.allow_incomplete)
        if args.command == "plan":
            record = plan(record, args.batch_size, args.limit_batches)
    atomic_json(args.out, record)


if __name__ == "__main__":
    main()
