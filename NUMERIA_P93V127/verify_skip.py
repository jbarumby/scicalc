"""V127 rational omission budget for the regular GL144 contribution only."""
import argparse
import hashlib
import json
from fractions import Fraction as F
from math import factorial
from pathlib import Path

SOURCES = {
    "gl144": "492462a3d23b48aa0383b8cbdebe26de2a1eb482b15f738b81c8aaf18be18fd5",
    "symbol": "e5cbe8683f567a17323869d5b0bee1242637e96c810ea2fc454b1a5adca0e453",
    "joint": "e68ce85d5b376ccc8d03a250ab67fa8af6bbe8161a2c58ce0ba10bb2d0bab33c",
}
def require(ok, why):
    if not ok:
        raise ArithmeticError(why)

def load(path, name):
    raw = path.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == SOURCES[name], name + " hash")
    return json.loads(raw)

def run(gl144, symbol, joint):
    q, s, v = (load(path, name) for path, name in
               zip((gl144, symbol, joint), ("gl144", "symbol", "joint")))
    panels = [(F(l), F(r), j) for l, r, j in q["panels"]]
    require(len(panels) == 349 and panels[0][0] == 0 and panels[-1][1] == 4500
            and all(l < r for l, r, _ in panels)
            and all(a[1] == b[0] for a, b in zip(panels, panels[1:])), "partition")
    require(q["rule_order"] == 144 and q["positive_weight_count"] == 144, "GL rule")
    require(0 < F(s["archived_max_beta_exact"]) < 1, "historical beta cap")
    require([x["parity"] for x in v["parities"]] == [0, 1], "both parities")
    require(all(0 < F(*map(int, x["R_frobenius_squared_exact"])) < 10**114
                for x in v["parities"]), "R norm cap")
    T = F(240)
    selected = [x for x in panels if x[1] <= T]
    require(len(selected) == 78 and selected[-1][1] == T, "prefix")
    r = 2 * (F(1568, 1000) * T)**1200 / factorial(1200)
    b, d = 44*T*r, 22*T*r*r
    require(b < F(1, 10**80), "cross budget")
    require(d < F(1, 10**165), "diagonal budget")
    require(10**57*b+d < F(1, 10**22), "preconditioned budget")
    return {"schema": "NUMERIA.P93V127.LOW_GL_SKIP.1",
            "cutoff": 240, "panels_skipped": 78, "panels_remaining": 271,
            "nodes_skipped": 78*144, "nodes_remaining": 271*144,
            "B_norm_upper_strict": "1e-80", "D_norm_upper_strict": "1e-165",
            "preconditioned_joint_perturbation_upper_strict": "1e-22",
            "scope": "regular and directional GL contributions only; conditional on historical operator premises",
            "head650_release": False, "crossing_certified": False, "RH_certified": False}

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for name in SOURCES:
        ap.add_argument("--"+name, type=Path, required=True)
    args = ap.parse_args()
    print(json.dumps(run(args.gl144, args.symbol, args.joint), sort_keys=True, indent=2))
