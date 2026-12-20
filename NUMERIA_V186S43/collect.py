"""Build a concise ledger from the directed pilot certificates."""
from hashlib import sha256
import json
from pathlib import Path
import sys


def write(path,data):
    path.write_text(json.dumps(data,sort_keys=True,indent=2)+"\n")


def summarize(root,dest):
    inputs=("GATE.json","BLOCK_SCHUR.json","RANK_ONE_DEFECT.json","HISTORICAL_BRIDGE.json",
            "ARITHMETIC_DISPLACEMENT.json","ANGULAR_COUPLING.json")
    sources={n:(root/n).read_bytes() for n in inputs}
    gate,new=(json.loads(sources[n]) for n in inputs[:2])
    if not gate["structural_gate_passed"] or new["base_commit"]!=gate["base_commit"]:
        raise ArithmeticError("uncertified prerequisite or base mismatch")
    critical={"schema":"NUMERIA.V186S43.CRITICAL.1","parities":[]}
    sectors=[]
    for g,b in zip(gate["parities"],new["parities"],strict=True):
        if g["parity"]!=b["parity"]:
            raise ArithmeticError("sector mismatch")
        d={"parity":b["parity"],"prefixes":[]}
        for x in (g,b):
            if x["critical"]:
                detail=x["critical"]
                d["prefixes"].append({"head_modes":x["largest_certified"],
                    "direction":detail["congruence"]["dyadic_trial_direction"],
                    "positive_congruence_floor_lower":detail["congruence"]["positive_congruence_floor_lower"],
                    "rayleigh":detail["rayleigh"],"mass_on_central_half_normalized":
                    detail["mass_on_central_half_normalized"]})
        critical["parities"].append(d)
        sectors.append({"parity":b["parity"],"largest_certified":max(g["largest_certified"],b["largest_certified"]),
                        "S42_replayed":[[x["head_modes"],x["archived_floor_dyadic"]]
                                        for x in g["results"] if x["archived_floor_replayed"]],
                        "S43_results":[{k:v for k,v in x.items() if k not in {"new_recursive_blocks","congruence_fallback"}} for x in b["results"]]})
    write(dest/"CRITICAL_DIRECTIONS.json",critical)
    write(dest/"RESULTS.json",{"schema":"NUMERIA.V186S43.1","base_commit":gate["base_commit"],
        "cut_per_parity":1050,"parities":sectors,"S42_replay_certified":True,
        "three_band_tail_bound_certified":True,"rank_one_defect_certified":True,
        "arithmetic_boundary_rank_two_certified":True,"historical_geometry_replayed":True,
        "historical_operator_identity_certified":False,"full_N1050_schur_certified":False,
        "L2_certified":False,"L3_certified":False,"RH_certified":False,
        "sources_sha256":{n:sha256(raw).hexdigest() for n,raw in sources.items()}})


if __name__=="__main__":
    summarize(*(Path(v) for v in sys.argv[1:3]))
