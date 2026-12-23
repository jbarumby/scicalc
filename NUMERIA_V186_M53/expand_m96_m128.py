"""Expand M53 without modifying historical sources. Run in a fresh process."""
import argparse
import json
from pathlib import Path
import assembly
import m53
from flint import ctx

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("dimension", type=int, choices=(96,128))
    parser.add_argument("parity", type=int, choices=(0,1))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    ctx.prec = 1024
    assembly.H = m53.H = args.dimension
    result = m53.solve(args.parity)
    if result["head_max"] != args.dimension:
        raise RuntimeError("dimension mismatch")
    passes = {r["h"] for r in result["trials"] if r["status"] == "pass"}
    result["target_certified"] = set(range(52,args.dimension+1)) <= passes
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
    if not result["target_certified"]:
        raise SystemExit(2)

if __name__ == "__main__":
    main()
