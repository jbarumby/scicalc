"""Attach a directed band floor for the missing rows J through 1049."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from flint import arb,ctx
from NUMERIA_V186S31.certify import N,lower,upper
from NUMERIA_V186S32.spatial_tail import arch_binet
from NUMERIA_V186S37.pilot_congruence import endpoint

from .bands import concentration

INTERMEDIATE_PIN="e8eae71c58454923c3c1a04d1def6a37c8cb0e0834faf4b85cc6969282e82e32"
FREQUENCIES=(1280,1950,2600)
CUTS=(N,N+512,N+1024)


def split_floors(d,heights,gs,theta):
    if len(heights)!=len(gs) or not (d>0 and 0<theta<1):
        raise ArithmeticError("invalid nested projection parameters")
    credits=[]
    loss=[]
    previous=arb(0)
    for h,g in zip(heights,gs,strict=True):
        if not (h>previous and 0<=g<1):
            raise ArithmeticError("nonpositive spectral increment or invalid trace")
        inc=h-previous
        credits.append(inc*(1-(1+1/theta)*g))
        loss.append(inc*theta)
        previous=h
    result=[(d+sum(credits[:i],arb(0))-sum(loss[i:],arb(0))).lower()
            for i in range(len(heights)+1)]
    if not (result[0]>0 and all(a<b for a,b in zip(result,result[1:]))):
        raise ArithmeticError("no certified positive four-band floor")
    return result


def evaluate(path):
    raw=path.read_bytes()
    if sha256(raw).hexdigest()!=INTERMEDIATE_PIN:
        raise ArithmeticError("intermediate compression SHA-256 mismatch")
    source=json.loads(raw)
    if source["historical_cut_N_per_parity"]!=1050:
        raise ArithmeticError("expected historical cut")
    w=Fraction(source["width_exact"])
    theta=arb((1,-16))
    rows=[]
    with ctx.workprec(384):
        for item in source["compression_certificates"]:
            J=item["legendre_cut_per_parity"]
            if J not in (544,550,600) or not item["compression_certified"]:
                continue
            p=("even","odd").index(item["parity"])
            d=endpoint(item["physical_compression_floor_lower"])
            plateau=endpoint(item["alpha_at_r_lower"])
            heights=[(arch_binet(s)-plateau).lower() for s in FREQUENCIES]
            gs=[concentration(w,p,s,cut-N) for s,cut in zip(FREQUENCIES,CUTS,strict=True)]
            floors=split_floors(d,heights,gs,theta)
            rows.append({"J":J,"parity":p,"band_starts":[J,*CUTS],"Binet_thresholds":list(FREQUENCIES),
                         "baseline_lower":lower(d),"plateau_lower":lower(plateau),
                         "floor_lower":[lower(f) for f in floors],
                         "trace_upper":[upper(g) for g in gs]})
    if len(rows)!=6:
        raise ArithmeticError("incomplete intermediate parities")
    return {"schema":"NUMERIA.S44.FOUR_BAND_FLOORS.1","historical_cut_per_parity":N,
            "scope":"directed diagonal Loewner floors inside Q_J",
            "intermediate_source_sha256":INTERMEDIATE_PIN,"theta":"1/65536",
            "rows":rows,"full_head_tail_coupling_certified":False}


if __name__=="__main__":
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("source",type=Path)
    cli.add_argument("out",type=Path)
    args=cli.parse_args()
    args.out.write_text(json.dumps(evaluate(args.source),sort_keys=True,indent=2)+"\n")
