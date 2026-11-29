"""Run the V46 reinforced assembly with rigorous band-specific caps."""
from fractions import Fraction as F
from copy import deepcopy
from pathlib import Path
import argparse
import json
from NUMERIA_P93V46_BANDS.bands import run as old_bands
from .symbol_caps import run as caps, check

def adjusted_bands():
    result=deepcopy(old_bands())
    proof=caps()
    rows=proof["bands"]
    for candidate in result["candidates"]:
        for band,bound in zip(candidate["bands"],rows,strict=True):
            check((band["left"],band["right"])==(bound["left"],bound["right"]),"band mismatch")
            cap=F(bound["cap"])
            old=F(band["schur_gram_coefficient_upper"])
            new=old*cap**2/19**2
            check(0<new<=old,"Loewner monotonicity")
            band["old_schur_gram_coefficient_upper"]=str(old)
            band["symbol_cap"]=str(cap)
            band["schur_gram_coefficient_upper"]=str(new)
        candidate["old_max_weighted_gram_coefficient"]=candidate["max_weighted_gram_coefficient"]
        candidate["max_weighted_gram_coefficient"]=str(max(F(b["schur_gram_coefficient_upper"]) for b in candidate["bands"]))
    result["schema"]="NUMERIA.P93V47.CAPPED_BANDS.1"
    result["symbol_cap_certificate"]=proof
    return result

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path)
    args=p.parse_args()
    data=json.dumps(adjusted_bands(),indent=2)+"\n"
    if args.out: args.out.write_text(data)
    else: print(data,end="")
