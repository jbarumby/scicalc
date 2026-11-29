"""Direct outer Schur condition with a single cutoff; exact budget comparisons."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import json
from NUMERIA_P93V48_DEFICIT.upgrade import run as floors
from NUMERIA_P93V46_BANDS.bands import run as bands, check
from NUMERIA_P93V47_CAPS.symbol_caps import run as caps
ROOT=Path(__file__).resolve().parents[1]
GAMMA=F(13,10**76)
EDGE_NORM2=600000
def decode(pair):
    m,e=pair
    return F(int(m))*F(2)**e

@lru_cache(maxsize=1)
def verified_floors():
    return floors()

@lru_cache(maxsize=1)
def run():
    floor_data=verified_floors()
    bd=bands()
    cp=caps()
    archived=json.loads((ROOT/"NUMERIA_P93V40/edge_schur_complement.json").read_text())
    check(F(floor_data["used_c"])==F(1387,1000) and F(floor_data["exact_collatz"])<F(floor_data["used_c"]),"scalar cap")
    check(0<decode(archived["edge_coefficient_upper_dyadic"])<GAMMA<F(2,10**75),"gamma cap")
    outer=[r for r in archived["results"] if r["modes"]==3309]
    check(len(outer)==2 and {r["parity"] for r in outer}=={0,1},"archived parities")
    check(all(GAMMA<decode(r["required_head_endpoint_weight_upper_dyadic"]) for r in outer),"edge monotonicity")
    by_n={r["inner_split"]:r for r in floor_data["rows"]}
    records=[]
    for c in bd["candidates"]:
        n=c["inner_split"]; floor=by_n[n]; mu=F(floor["tail_floor_lower"])
        check(floor["certified"] and mu>F(c["tail_floor"]),"floor")
        rows=[]
        weights=[F(b["young_weight"]) for b in c["bands"]]+[F(c["pole_weight"]),F(c["edge_weight"])]
        check(sum(weights)==1 and min(weights)>0,"weights")
        for b,s,w in zip(c["bands"],cp["bands"],weights):
            check((b["left"],b["right"])==(s["left"],s["right"]),"band endpoints")
            cap=F(s["cap"]); direct_cap=F(18) if b["left"]==0 else cap
            old=cap**2*F(b["g_upper"])/(w*mu)
            new=direct_cap**2*F(b["g_upper"])/(w*mu)
            check(0<new<=old,"spectral order")
            rows.append(dict(left=b["left"],right=b["right"],rho=b["rho"],g_upper=b["g_upper"],cap=str(direct_cap),young_weight=str(w),schur_gram_coefficient_upper=str(new)))
        old_edge_cross=F(2,10**75)**2*EDGE_NORM2/(weights[8]*mu)
        edge_cross=GAMMA**2*EDGE_NORM2/(weights[8]*mu)
        check(edge_cross<old_edge_cross,"edge cross order")
        edge_total=GAMMA+edge_cross
        check(all(edge_total<decode(r["required_head_endpoint_weight_upper_dyadic"])+old_edge_cross for r in outer),"rank order")
        records.append(dict(inner_split=n,outer_split=n,tail_floor=str(mu),bands=rows,pole_weight=str(weights[7]),edge_weight=str(weights[8]),gamma_upper=str(GAMMA),edge_cross_coefficient_upper=str(edge_cross),edge_total_coefficient_upper=str(edge_total),edge_cross_ratio=str(edge_cross/old_edge_cross),max_gram_coefficient=str(max(F(b["schur_gram_coefficient_upper"]) for b in rows)),dropped_old_outer_W=True,dominates_v48=True))
    return dict(schema="NUMERIA.P93V49.DIRECT_OUTER.1",scope="single Schur sufficient condition; inherited analytic bounds and verified floors; complete heads unverified",reference_outer_split=3309,candidates=records,crossing_certified=False)

if __name__=="__main__": print(json.dumps(run(),indent=2))
