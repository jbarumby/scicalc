"""Directed physical pilots with the start of the infinite complement moved to J."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
import json
from math import factorial
from pathlib import Path
from time import monotonic

from flint import acb, arb, arb_mat, ctx

from NUMERIA_V186S31.certify import ball, envelope, inputs, lower, upper
from NUMERIA_V186S37.physical_probes import ACTIVE_TERMS, N
from NUMERIA_V186S37.pilot_congruence import endpoint
from NUMERIA_V186S41.angular import enclosure
from NUMERIA_V186S41.high_arch import expansion
from NUMERIA_V186S41.physical import prefix, row_norm
from NUMERIA_V186S43.block_schur import certified_floor
from NUMERIA_V186S43.physical import congruence_floor, diagnose_failure
from NUMERIA_V186S43.structural import spatial_gram, spatial_rows

from .angular import directional
from .four_bands import CUTS, evaluate
from .intermediate_tail import authenticate
from .inverse_power import inverse_power_entries
from .moments import components, moments


STARTS = (544, 550, 600)
TARGETS = (16, 24, 32)
ORDER = 20
RANK = 20
EVANESCENT_CUTOFF = 500


def digamma_residue(width, p, cut, order=ORDER):
    """Bound the S41 remainder acting on Q_cut with 0 < a*500 < 2*cut+p."""
    coefficients, remainder = expansion(order)
    t = arb(EVANESCENT_CUTOFF)
    _, _, _, factor, decay = envelope(width, t, p, cut=cut)
    mass = (-factor * (-decay*t).expm1()).upper()
    a = ball(width)
    n = 2*cut+p
    double_factorial = factorial(2*n+1)//(2**n*factorial(n))
    first = 2*a*(2*n+1)/arb.pi()*(a**n/double_factorial)**2
    ratio = a**4/((2*n+1)*(2*n+3)**2*(2*n+5))
    low_arch = (arb(1)/4).digamma()+arb(2).log()
    high_arch = acb(arb(1)/4,arb(1)/2).digamma().real+arb(2).log()
    if not (n >= 2*order and ratio < arb(1)/2 and low_arch.abs_upper() < 10
            and high_arch.abs_upper() < 10):
        raise ArithmeticError("small-frequency tail conditions")
    small_symbol = ball(sum(map(abs, coefficients))+11)
    low = 2*first*small_symbol**2/(2*n-4*order+1)
    high = ball(remainder)/t**(2*order+2)
    return (low + mass*ball(remainder)**2 + high**2).sqrt().upper()


def pole_cross(width, cut):
    a = ball(width)
    return (4*a*a.exp()*(a/2)**(2*cut)/factorial(2*cut)).upper()


def assemble_bands(width, p, common, h, breaks):
    t0 = monotonic()
    modes = list(range(p,p+2*h,2))
    start, far = breaks[0], breaks[-1]
    shifts = [(arb(q).log()/ball(width),arb(r).log()/arb(q).sqrt()) for q,r in ACTIVE_TERMS]
    arch, a, pole = components(width,modes,p,shifts,common)
    translation, quadrature = spatial_gram(shifts,modes)
    degrees, rows, precisions = spatial_rows(width,ACTIVE_TERMS,modes,p,2*(far-1)+p)
    if len(degrees) != far:
        raise ArithmeticError("incomplete translated response degree coverage")
    arithmetic_far = translation-rows.transpose()*rows
    log_far = directional(modes,2*far+p,RANK)
    if inverse_power_entries(width,p,h,ORDER,cut=start):
        raise ArithmeticError("inverse power entered the coupling support")

    roots = [arb(2*m+1).sqrt() for m in modes]
    signed = []
    for i,n in enumerate(degrees[start:],start):
        root = arb(2*n+1).sqrt()
        signed.append([root*roots[j]/((n-m)*(n+m+1))-rows[i,j] for j,m in enumerate(modes)])

    grams = []
    for left,right in zip(breaks,breaks[1:]):
        block = arb_mat(signed[left-start:right-start])
        grams.append(block.transpose()*block)
    print(f"parity={p} shared assembly {monotonic()-t0:.2f}s",flush=True)
    return arch-a+pole, grams, arithmetic_far, log_far, {
        "quadrature":quadrature,"primitive_precisions":precisions,
        "signed_row_interval":[start,far],"inverse_power_entries":0}



def assemble(width,p,common,h):
    head,grams,arithmetic_far,log_far,meta=assemble_bands(width,p,common,h,(*STARTS,*CUTS))
    near={j:sum(grams[i:3],arb_mat(h,h)) for i,j in enumerate(STARTS)}
    return head,near,grams[3:],arithmetic_far,log_far,meta


def bound_for_cut(width, p, J, floors, assembly, targets):
    head, near, captured, arithmetic_far, log_far, _ = assembly
    residue = digamma_residue(width,p,J)
    pole = pole_cross(width,J)
    y, nu = arb(1)/64, arb(1)/256
    b0,b1,b2,b3 = floors
    far = (1+y)*arithmetic_far+(1+1/y)*log_far
    debt = (1+nu)*(near[J]/b0+captured[0]/b1+captured[1]/b2+far/b3)
    for i in range(debt.nrows()):
        debt[i,i] += (1+1/nu)*(residue+pole)**2/b0
    if not all(value.is_finite() for matrix in (head,debt) for value in matrix.entries()):
        raise ArithmeticError("nonfinite enclosure in the moved-cut pilot")
    progress, last = [], 0
    for h in targets:
        H, G = prefix(head,h), prefix(debt,h)
        test = congruence_floor(H-G)
        if test is None:
            test = certified_floor(H-G)
        if test is None:
            cause = diagnose_failure(H,G,last)
            progress.append({"head_modes":h,"status":"inconclusive","diagnosis":cause})
            print(f"parity={p} J={J} h={h} inconclusive ({cause['cause']})",flush=True)
            break
        floor, witness = test
        physical = min(floor,b0)/(1+(row_norm(G)/b0).sqrt())**2
        progress.append({
            "head_modes":h,"status":"certified","Schur_floor_dyadic":enclosure(floor)["lo"],
            "physical_floor_lower":lower(physical),
            "method":witness["method"] if isinstance(witness,dict) else "recursive_shifted_Cholesky",
            "witness":witness})
        last = h
        print(f"parity={p} J={J} h={h} Schur lower {enclosure(floor)['lo']}",flush=True)
    return {"J":J,"parity":p,"largest_certified_head":last,
            "digamma_residue_upper":upper(residue),"pole_cross_upper":upper(pole),
            "band_floors_lower":[lower(f) for f in floors],"progress":progress}


def run(args):
    authenticate(args.s37)
    band_raw = args.bands.read_bytes()
    band_cert = json.loads(band_raw)
    if band_cert != evaluate(args.intermediate):
        raise ArithmeticError("four-band proof replay differs")
    charts = {(row["J"],row["parity"]):row for row in band_cert["rows"]}
    if set(charts) != {(j,p) for j in STARTS for p in (0,1)}:
        raise ArithmeticError("unexpected moved cuts or sectors")
    with ctx.workprec(args.bits):
        width, _ = inputs(args.s37/"NUMERIA_V186S32/sources/v97-prepared.zip")
        if width != F(json.loads(args.intermediate.read_bytes())["width_exact"]):
            raise ArithmeticError("historical semilength mismatch")
        h = max(args.targets)
        common, moment_info = moments(width,2*(2*h-1),reflected=True)
        results, reports = [], []
        for p in ((0,1) if args.parity is None else (args.parity,)):
            assembly = assemble(width,p,common,h)
            reports.append({"parity":p,**assembly[-1]})
            for J in STARTS:
                chart = charts[J,p]
                if chart["band_starts"] != [J,*CUTS]:
                    raise ArithmeticError("tail band degree partition differs")
                floors = tuple(endpoint(value) for value in chart["floor_lower"])
                results.append(bound_for_cut(width,p,J,floors,assembly,args.targets))
    return {
        "schema":"NUMERIA.S44.MOVED_CUT_PILOT.1","width_exact":str(width),"bits":args.bits,
        "historical_cut_N_per_parity":N,"comparison_cuts":list(STARTS),"tested_heads":args.targets,
        "four_bands_sha256":sha256(band_raw).hexdigest(),"four_bands_replayed":True,
        "archimedean_moments":moment_info,"assembly":reports,"parities_and_cuts":results,
        "physical_pilot_scope":"E_h plus Q_J at the historical semilength",
        "full_head_tail_coupling_certified":False,"L2_certified":False,"L3_certified":False,"RH_certified":False}


def main():
    parser = ArgumentParser(description=__doc__)
    for name in ("s37","bands","intermediate","out"):
        parser.add_argument("--"+name,required=True,type=Path)
    parser.add_argument("--bits",default=768,type=int)
    parser.add_argument("--parity",type=int,choices=(0,1))
    parser.add_argument("--targets",default=list(TARGETS),type=int,nargs="+")
    args = parser.parse_args()
    if args.targets != list(TARGETS[:len(args.targets)]) or not 384 <= args.bits <= 2048:
        raise ValueError("expected 16, 16 24, or 16 24 32, with directed working precision between 384 and 2048")
    args.out.write_text(json.dumps(run(args),sort_keys=True,separators=(",",":"))+"\n")


if __name__=="__main__":
    main()
