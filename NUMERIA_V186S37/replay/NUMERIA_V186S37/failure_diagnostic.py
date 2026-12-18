"""Locate the next excluded pivot in the particular Schur lower bounds tested."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from flint import arb, ctx

from NUMERIA_V186S31.certify import ball, need
from .extended_congruence import data_block, cholesky_diagonal
from .physical_probes import interval_pair
from .weighted_probes import ldl_lower_pivots


def diagnose(path):
    raw=json.loads(path.read_bytes())
    need(raw["cut_per_parity"]==1050, "fixed head cut")
    findings=[]
    with ctx.workprec(384):
        for p,row in sorted(raw["parities"].items()):
            largest=max(v["size"] for v in row["scans"] if v["passed"])
            n=largest+1
            H,C,A,L,r,_,near,far,I=data_block(row,n)
            checks=[]
            for t_str in ("1/2","1/8","1/32","1/128","1/512","1/2048"):
                t=ball(F(t_str))
                loss=(1+t)*(C/near+((1+t)*A+(1+1/t)*L)/far)+I*((1+1/t)*r*r/near)
                pivots=ldl_lower_pivots(H-loss,arb(0))
                failed=[(j,x) for j,x in enumerate(pivots,1) if not x>0]
                checks.append({"Young_parameter":t_str,
                               "first_unresolved_or_nonpositive_pivot":failed[0][0] if failed else None,
                               "pivot_enclosure":interval_pair(failed[0][1]) if failed else None,
                               "surrogate_pivot_strictly_negative":bool(failed and failed[0][1]<0)})
            findings.append({"parity":("even","odd")[int(p)],
                             "next_head_modes":row["head_modes"][:n],
                             "head_isolated_positive":cholesky_diagonal(H,arb(0)) is not None,
                             "scans":checks})
    return {"schema":"NUMERIA.V186S37.SCHUR_SURROGATE_NEXT_PREFIX.1","N":1050,
            "scope":"failure of explicit sufficient lower bounds; no physical negative witness",
            "findings":findings,"L2_certified":False,"L3_certified":False,"RH_certified":False}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("anisotropic",type=Path)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    args.out.write_text(json.dumps(diagnose(args.anisotropic),sort_keys=True,indent=2)+"\n")
