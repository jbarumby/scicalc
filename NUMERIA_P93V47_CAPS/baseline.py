"""Extend the archived V40 directional certificate without changing its infinite cut."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from NUMERIA_P93V40.directional_assembly import assemble_directional_base
from NUMERIA_P93V40.directional_progression import (
    INFINITE_CUT, from_assembly, progression_from_stages,
)

REFERENCE = Path(__file__).resolve().parents[1] / "NUMERIA_P93V40" / "edge_directional_progression_600.json"
CHECKPOINTS = (400, 600, 800, 1000, 1250, 1500)
BITS = 512
ORDER = 120

def write_json(path, value):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")
    tmp.replace(path)

def validate_history(reference, stages):
    if reference["infinite_cutoff_per_parity"] != INFINITE_CUT or INFINITE_CUT != 3309:
        raise ArithmeticError("unexpected infinite cutoff")
    if (reference["precision_bits"], reference["quadrature_order"]) != (BITS, ORDER):
        raise ArithmeticError("historical precision or quadrature changed")
    if len(reference["stages"]) != 2:
        raise ArithmeticError("unexpected historical stages")
    for old, new in zip(reference["stages"], stages):
        if old != new or not new["certified"]:
            raise ArithmeticError("historical replay mismatch")

def validate_chain(stages):
    for i, stage in enumerate(stages):
        if len(stage["sectors"]) != 2 or {s["parity"] for s in stage["sectors"]} != {0, 1}:
            raise ArithmeticError("both distinct parities required")
        if stage["certified"] != all(s["status"] == "certified" for s in stage["sectors"]):
            raise ArithmeticError("inconsistent stage status")
        if i:
            old = stages[i-1]
            if not old["certified"] or stage["leading_block_per_parity"] != old["modes_per_parity"]:
                raise ArithmeticError("progression passed an uncertified or mismatched block")
            old_hashes = {s["parity"]:s["corrected_head_sha256"] for s in old["sectors"]}
            if any(s.get("retained_head_sha256") != old_hashes[s["parity"]] for s in stage["sectors"]):
                raise ArithmeticError("retained corrected block digest mismatch")

def run(target, out):
    raw = REFERENCE.read_bytes()
    reference = json.loads(raw)
    validate_history(reference, [])
    out.mkdir(parents=True, exist_ok=True)
    base, retained, split = (), (), 200
    stages = []
    for modes in CHECKPOINTS:
        if modes > target:
            break
        print(f"ASSEMBLY {modes}, inherited {split if stages else 0}, cut {INFINITE_CUT}", flush=True)
        base, metadata = assemble_directional_base(modes, BITS, base, order=ORDER)
        retained, report = from_assembly(base, metadata, split, BITS, retained)
        stages.append(report)
        # Save even an inconclusive stage before checking historical identity.
        write_json(out / f"stage_{modes}.json", report)
        validate_history(reference, stages[:2])
        validate_chain(stages)
        result = progression_from_stages(stages, BITS, ORDER, target)
        result["reference_sha256"] = sha256(raw).hexdigest()
        result["largest_certified_prefix"] = max((s["modes_per_parity"] for s in stages if s["certified"]), default=0)
        result["target_certified"] = bool(modes == target and report["certified"])
        result["full_infinite_head_certified"] = False
        write_json(out / "progression.json", result)
        print(json.dumps({"modes":modes,"certified":report["certified"],
                          "sectors":[{"parity":q["parity"],"status":q["status"]} for q in report["sectors"]]}),flush=True)
        if not report["certified"]:
            return False
        split = modes
    return bool(stages and stages[-1]["modes_per_parity"] == target and stages[-1]["certified"])

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--target",type=int,choices=(800,1000,1250,1500),default=1500)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    ok=run(args.target,args.out)
    print("TARGET_CERTIFIED" if ok else "TARGET_INCONCLUSIVE",flush=True)
    return 0 if ok else 2

if __name__=="__main__":
    raise SystemExit(main())
