"""Progressive finer-band trials on the physical E_h plus Q_600 space."""

from argparse import ArgumentParser
from fractions import Fraction as F
import json
from pathlib import Path

from flint import arb, arb_mat, ctx

from NUMERIA_V186S31.certify import inputs, lower, upper
from NUMERIA_V186S32.spatial_tail import arch_binet
from NUMERIA_V186S37.pilot_congruence import endpoint
from NUMERIA_V186S41.angular import enclosure
from NUMERIA_V186S41.physical import prefix, row_norm
from NUMERIA_V186S43.block_schur import certified_floor
from NUMERIA_V186S43.physical import congruence_floor, diagnose_failure

from .bands import concentration
from .four_bands import CUTS, evaluate, split_floors
from .intermediate_tail import authenticate
from .moments import moments
from .moved_cut import N, assemble_bands, digamma_residue, pole_cross


J, H = 600, 16
TARGETS = (16,24,32)
BREAKS = (600,650,700,800,900,*CUTS)
FREQUENCIES = (800,865,990,1110,1280,1950,2600)


def weight_debt(width,p,floors,grams,arithmetic,log):
    y,nu=arb(1)/64,arb(1)/256
    residue=digamma_residue(width,p,J)
    pole=pole_cross(width,J)
    parts=[(1+nu)*g/b for g,b in zip(grams,floors[:-1],strict=True)]
    parts.append((1+nu)*((1+y)*arithmetic+(1+1/y)*log)/floors[-1])
    err=(1+1/nu)*(residue+pole)**2/floors[0]
    n=arithmetic.nrows()
    parts.append(arb_mat(n,n,[err if i==j else arb(0) for i in range(n) for j in range(n)]))
    return parts,residue,pole


def test_prefix(head,debt,parts,floors,p,h,last):
    trial=congruence_floor(head-debt)
    if trial is None:
        trial=certified_floor(head-debt)
    if trial is not None:
        floor,witness=trial
        physical=min(floor,floors[0])/(1+(row_norm(debt)/floors[0]).sqrt())**2
        print(f"parity={p} refined J600 h{h} Schur lower {enclosure(floor)['lo']}",flush=True)
        return {"status":"certified","Schur_floor_dyadic":enclosure(floor)["lo"],
                "physical_floor_lower":lower(physical),"witness":witness}

    failure=diagnose_failure(head,debt,last)
    result={"status":"inconclusive","diagnosis":failure}
    if "dyadic_direction" in failure:
        values=failure["dyadic_direction"]
        size=len(values)
        vector=arb_mat(size,1,[arb((int(m),e)) for m,e in values])
        norm=(vector.transpose()*vector)[0,0]
        labels=[f"{a}:{b}" for a,b in zip(BREAKS,BREAKS[1:])]+[f"from {BREAKS[-1]}","residue and pole"]
        margins=[(vector.transpose()*prefix(part,size)*vector)[0,0]/norm for part in parts]
        index=max(range(len(margins)),key=lambda i:margins[i].lower())
        result["directional_debit_breakdown"]=[
            {"band":label,"Rayleigh":enclosure(v)} for label,v in zip(labels,margins,strict=True)]
        result["largest_directional_debit_band"]=(labels[index] if all(
            margin.upper()<margins[index].lower() for i,margin in enumerate(margins) if i!=index) else None)
    print(f"parity={p} refined J600 h{h} {failure['cause']}; largest={result.get('largest_directional_debit_band')}",flush=True)
    return result


def test_sector(width,p,common,base,targets):
    d,plateau=(endpoint(base[k]) for k in ("baseline_lower","plateau_lower"))
    heights=[(arch_binet(s)-plateau).lower() for s in FREQUENCIES]
    traces=[concentration(width,p,s,cut-N) for s,cut in zip(FREQUENCIES,BREAKS[1:],strict=True)]
    floors=split_floors(d,heights,traces,arb((1,-16)))
    head,grams,arithmetic,log,meta=assemble_bands(width,p,common,max(targets),BREAKS)
    parts,residue,pole=weight_debt(width,p,floors,grams,arithmetic,log)
    debt=sum(parts,arb_mat(head.nrows(),head.ncols()))
    row={"parity":p,"floors_lower":[lower(f) for f in floors],
         "traces_upper":[upper(f) for f in traces],
         "digamma_residue_upper":upper(residue),"pole_cross_upper":upper(pole),
         "assembly":meta}
    last=0
    progress=[]
    for h in targets:
        result=test_prefix(prefix(head,h),prefix(debt,h),parts,floors,p,h,last)
        if targets==[H]:
            row.update(result)
            return row
        progress.append({"head_modes":h,**result})
        if result["status"]!="certified":
            break
        last=h
    return {**row,"largest_certified_head":last,"progress":progress}


def main():
    parser=ArgumentParser(description=__doc__)
    for name in ("s37","bands","intermediate","out"):
        parser.add_argument("--"+name,required=True,type=Path)
    parser.add_argument("--targets",nargs="+",type=int,default=[H])
    args=parser.parse_args()
    if args.targets!=list(TARGETS[:len(args.targets)]):
        raise ValueError("use increasing prefixes drawn from 16, 24, 32")
    authenticate(args.s37)
    charts=json.loads(args.bands.read_bytes())
    if charts!=evaluate(args.intermediate):
        raise ArithmeticError("four-band proof replay differs")
    with ctx.workprec(768):
        width,_=inputs(args.s37/"NUMERIA_V186S32/sources/v97-prepared.zip")
        if width != F(json.loads(args.intermediate.read_bytes())["width_exact"]):
            raise ArithmeticError("historical semilength mismatch")
        common, moment_info=moments(width,2*(2*max(args.targets)-1),reflected=True)
        results=[test_sector(width,p,common,next(row for row in charts["rows"]
                    if row["J"]==J and row["parity"]==p),args.targets) for p in (0,1)]
    report={"schema":"NUMERIA.S44.MOVED_CUT_REFINED_PILOT.1","width_exact":str(width),
            "cut_per_parity":J,"historical_cut_per_parity":N,"head_modes":max(args.targets),"bits":768,
            "theta":"1/65536","Young_weights":["1/64","1/256"],
            "breaks":list(BREAKS),"frequencies":list(FREQUENCIES),
            "moments":moment_info,"parities":results,"full_head_tail_coupling_certified":False,
            "L2_certified":False,"L3_certified":False,"RH_certified":False}
    if args.targets!=[H]:
        report["targets"]=args.targets
    args.out.write_text(json.dumps(report,sort_keys=True,separators=(",",":"))+"\n")


if __name__=="__main__":
    main()
