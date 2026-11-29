"""Rescale the V47 inner Schur weights with the improved certified floor."""
from fractions import Fraction as F
from NUMERIA_P93V47_CAPS.capped_bands import adjusted_bands as old_bands,check
from .upgrade import run as verify_floors,OLD,NEW
def adjusted_bands():
    data=old_bands()
    floors={r["inner_split"]:r for r in verify_floors()["rows"]}
    for c in data["candidates"]:
        old=F(c["tail_floor"]);new=F(floors[c["inner_split"]]["tail_floor_lower"])
        check(new>old,"strict floor improvement")
        for b in c["bands"]:
            b["schur_gram_coefficient_upper"]=str(F(b["schur_gram_coefficient_upper"])*old/new)
        c["old_tail_floor"]=str(old)
        c["tail_floor"]=str(new)
        c["max_weighted_gram_coefficient"]=str(max(F(b["schur_gram_coefficient_upper"]) for b in c["bands"]))
    data["schema"]="NUMERIA.P93V48.REINFORCED_BANDS.1"
    data["localized_scalar_increase"]=str(OLD-NEW)
    return data
