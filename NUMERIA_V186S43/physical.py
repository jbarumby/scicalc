"""Authenticate S42 and verify a strictly improved three-band Schur minorant."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from time import monotonic

from flint import arb,arb_mat,ctx
from NUMERIA_V186S31.certify import ball,inputs,lower,poles,upper
from NUMERIA_V186S37.physical_probes import ACTIVE_TERMS,N,arch_log_pair
from NUMERIA_V186S37.pilot_congruence import endpoint
from NUMERIA_V186S37.weighted_probes import coefficient_rows,full_spatial_gram
from NUMERIA_V186S41.angular import enclosure,loewner
from NUMERIA_V186S41.high_arch import corrected_norm
from NUMERIA_V186S41.physical import authenticate as authenticate_s37,critical,prefix,row_norm
from NUMERIA_V186S42.progression import authenticate_s41,head

from .block_schur import block,blocks_positive,certified_floor
from .structural import arch_moments,bands,components,gauss_nodes,polys,spatial_gram,spatial_rows

S42_MANIFEST="70cbc1c5acc0c0b66c629ad9745b70128e93e1d12a0b09216c2f1e1a07e2ac4e"
S42_COMMIT="ed13d6e84f6a7b6b3eddf932cd7bdd9d3c61893a"
GATE_TARGETS=(20,24,28,32)


def authenticate_s42(root):
    content=(root/"SHA256SUMS").read_bytes()
    if sha256(content).hexdigest()!=S42_MANIFEST:
        raise ArithmeticError("S42 manifest mismatch")
    for line in content.decode().splitlines():
        pin,name=line.split("  ",1)
        if sha256((root/name).read_bytes()).hexdigest()!=pin:
            raise ArithmeticError(f"S42 member mismatch: {name}")
    return json.loads((root/"NUMERIA_V186S42/SCHUR_PROGRESS.json").read_bytes())


def overlapping(X,Y,where):
    for i in range(X.nrows()):
        for j in range(X.ncols()):
            if not X[i,j].overlaps(Y[i,j]):
                raise ArithmeticError(f"{where} enclosure disjoint at {i},{j}")
    return X.nrows()*X.ncols()


def diagnose(H,arch,A,P,G,old,width,modes):
    certificate=critical(H-G)
    n=H.nrows()
    v=arb_mat(n,1,[arb((int(m),e)) for m,e in certificate["dyadic_trial_direction"]])
    nr=(v.transpose()*v)[0,0]

    def ray(X):
        return (v.transpose()*X*v)[0,0]/nr

    poly=sum((f*v[j,0]*(arb(2*m+1)/2).sqrt()
              for m,f in enumerate(polys(arb(0),modes[-1]))
              for j,degree in enumerate(modes) if m==degree))
    norm_check=sum((w*poly(t)**2 for t,w in gauss_nodes(modes[-1]+1,ctx.prec)),arb(0))
    if not norm_check.overlaps(nr):
        raise ArithmeticError("trial norm in spatial coordinates")
    central=sum((w*poly(t/2)**2/2 for t,w in gauss_nodes(modes[-1]+1,ctx.prec)),arb(0))/nr
    return {"congruence":certificate,
            "rayleigh":{"archimedean":enclosure(ray(arch)),"prime_translations_subtracted":enclosure(ray(A)),
                        "poles_signed":enclosure(ray(P)),"physical_head_upper_bound_on_Schur":enclosure(ray(H)),
                        "new_Schur_lower_bound":enclosure(ray(H-G)),"old_penalty":enclosure(ray(old)),
                        "new_penalty":enclosure(ray(G)),"penalty_fraction_of_head":enclosure(ray(G)/ray(H))},
            "mass_on_central_half_normalized":enclosure(central),
            "physical_interval_half_length":str(width/2)}


def congruence_floor(M):
    """Verify a dyadic physical shift by exact-coordinate congruence."""
    try:
        witness=critical(M)
    except ArithmeticError:
        return None
    n=M.nrows()
    X=arb_mat(n,n)
    for i,row in enumerate(witness["dyadic_triangular_preconditioner"]):
        for j,(m,e) in enumerate(row,i):
            X[i,j]=arb((int(m),e))
    delta=endpoint(witness["positive_congruence_floor_lower"])
    norm=row_norm(X.transpose()*X)
    ratio=(delta/norm).lower()
    m,e=ratio.man_exp()
    if int(m)<=0:
        raise ArithmeticError("invalid certified congruence floor")
    floor=arb((1,e+int(m).bit_length()-1))
    return floor,{"method":"dyadic_Gershgorin_congruence","positive_congruence_floor_lower":lower(delta),
                  "metric_row_norm_upper":upper(norm),"dyadic_triangular_preconditioner":
                  witness["dyadic_triangular_preconditioner"]}

def diagnose_failure(H,G,start):
    M=H-G
    k=next((s for s in range(start+1,H.nrows()+1)
            if blocks_positive(prefix(M,s),arb(0)) is None),None)
    if k is None:
        return {"cause":"positive_without_a_tested_shift"}
    W=prefix(M,k)
    v=arb_mat(k,1)
    v[k-1,0]=1
    if k>1:
        A=prefix(W,k-1).mid()
        B=block(W,0,k-1,k-1,1).mid()
        x=A.solve(-B).mid()
        for j in range(k-1):
            v[j,0]=x[j,0]
    nr=(v.transpose()*v)[0,0]
    result={}
    for name,X in (("physical_head",prefix(H,k)),("cross_majorant",prefix(G,k)),("Schur_minorant",W)):
        q=(v.transpose()*X*v)[0,0]/nr
        result[name]=enclosure(q)
    q=(v.transpose()*W*v)[0,0]/nr
    return {"first_unresolved_prefix_at_zero_shift":k,
            "cause":"negative_direction_of_minorant" if q<0 else "factorization_inconclusive",
            "rayleigh":result,"max_radius_row_sum_upper":upper(max(
                sum((W[i,j].rad() for j in range(k)),arb(0)) for i in range(k))),
            "dyadic_direction":[enclosure(v[j,0])["lo"] for j in range(k)]}


def sector(width,p,d,targets,common,archived):
    h=max(targets)
    modes=list(range(p,p+2*h,2))
    first=2*(N+1024)+p
    middle=2*(N+512)+p
    order=12 if archived else 20
    rank=10 if archived else 20
    if N!=1050 or modes[-1]+2*order>=2*N+p:
        raise ArithmeticError("fixed cut/inverse powers are not separated")
    shifts=[(arb(q).log()/ball(width),arb(r).log()/arb(q).sqrt()) for q,r in ACTIVE_TERMS]
    arch,A,P=components(width,modes,p,shifts,common)
    H=arch-A+P
    gram,qinfo=spatial_gram(shifts,modes)
    degrees,rows,bits=spatial_rows(width,ACTIVE_TERMS,modes,p,first-2)
    if not all(x.is_finite() for x in H.entries()+gram.entries()+rows.entries()):
        raise ArithmeticError("nonfinite source matrix")
    independent={}
    if archived:
        subset=modes[:4]
        Hd=head(width,subset,p,shifts)
        independent["physical_head_entries"]=overlapping(prefix(H,4),Hd,"head")
        independent["full_spatial_Gram_entries"]=overlapping(prefix(gram,4),full_spatial_gram(shifts,subset),"Gram")
        subset_rows,ref,_=coefficient_rows(width,ACTIVE_TERMS,subset,p,first-2)
        select=[0,1,N-1,N,N+511,N+512,N+1023]
        if subset_rows!=degrees:
            raise ArithmeticError("row degree mismatch")
        independent["translation_row_entries"]=overlapping(
            arb_mat(len(select),4,[rows[i,j] for i in select for j in range(4)]),
            arb_mat(len(select),4,[ref[i][j] for i in select for j in range(4)]),"arithmetic rows")
    gram-=rows.transpose()*rows
    captured=[[],[]]
    for i,n in enumerate(degrees):
        if n>=2*N+p:
            captured[int(n>=middle)].extend(arch_log_pair(width,m,n)-rows[i,j] for j,m in enumerate(modes))
    signed=[arb_mat(512,h,x) for x in captured]
    G1,G2=(x.transpose()*x for x in signed)
    _,log,_=loewner(modes,first,rank=rank,eta=F(1,64))
    near,mid,far,band_info=bands(width,p,d)
    pole,_=poles(width)
    pole_norm=endpoint(pole["physical_cross_norm_upper_before_head_congruence"])
    eps=corrected_norm(width,p,order)
    I=arb_mat(h,h,[int(i==j) for i in range(h) for j in range(h)])
    nu=arb(1)/256
    err=I*((1+1/nu)*(eps+pole_norm)**2/near)
    y=arb(1)/64
    others=((1+y)*gram+(1+1/y)*log)/far
    old=(1+nu)*((G1+G2)/near+others)+err
    G=(1+nu)*(G1/near+G2/mid+others)+err
    gain=(1+nu)*(1/near-1/mid)*G2
    if not gain[0,0]>0:
        raise ArithmeticError("strict Loewner improvement not verified on a witness")
    band_info["strict_witness_coordinate_zero_gain_lower"]=lower(gain[0,0])
    def candidate(weight,balance):
        w,a=ball(weight),ball(balance)
        remainder=((1+w)*gram+(1+1/w)*log)/far
        return (1+a)*(G1/near+G2/mid+remainder)+I*((1+1/a)*(eps+pole_norm)**2/near)

    report=[]
    selected=G
    for k in targets:
        hk,gk,oldk=(prefix(m,k) for m in (H,G,old))
        row={"head_modes":k}
        if archived:
            rec=next(item for item in archived if item["head_modes"]==k)
            if rec["status"]!="certified" or rec["Young_weight"]!="1/64":
                raise ArithmeticError("unexpected archived certificate parameters")
            floor=arb((int(rec["Schur_floor_dyadic"][0]),rec["Schur_floor_dyadic"][1]))
            test=blocks_positive(hk-oldk,floor)
            row.update(archived_floor_dyadic=enclosure(floor)["lo"],archived_floor_replayed=test is not None,
                       old_recursive_blocks=test)
        new=certified_floor(hk-gk)
        chosen=G
        if new is None and not archived:
            new=congruence_floor(hk-gk)
        if new is None and not archived:
            trials=[]
            for weight in (F(1,64),F(1,256),F(1,1024),F(1,4096),F(1,16),F(1,4),F(1)):
                for balance in (F(1,256),F(1,4096),F(1,65536)):
                    if weight==F(1,64) and balance==F(1,256):
                        continue
                    trial_G=candidate(weight,balance)
                    M=hk-prefix(trial_G,k)
                    option=certified_floor(M)
                    if option is None:
                        option=congruence_floor(M)
                    trials.append({"far_Young_weight":str(weight),"error_Young_weight":str(balance),
                                   "certified":option is not None})
                    if option is not None and (new is None or option[0]>new[0]):
                        chosen=trial_G
                        new=option
                        row["selected_Young_weights"]=[str(weight),str(balance)]
            row["adaptation_trials"]=trials
        if new is None:
            row["status"]="inconclusive"
            row["isolated_head_floor_exists"]=certified_floor(hk) is not None
            row["failure_diagnostic"]=diagnose_failure(hk,gk,report[-1]["head_modes"] if report else 0)
            report.append(row)
            break
        selected=chosen
        gk=prefix(chosen,k)
        floor,trace=new
        physical=min(floor,near)/(1+(row_norm(gk)/near).sqrt())**2
        row.update(status="certified",Schur_floor_dyadic=enclosure(floor)["lo"],
                   physical_floor_lower=lower(physical))
        row["congruence_fallback" if isinstance(trace,dict) else "new_recursive_blocks"]=trace
        report.append(row)
    last=max((row["head_modes"] for row in report if row["status"]=="certified"),default=0)
    diag=diagnose(*(prefix(m,last) for m in (H,arch,A,P,selected,old)),width,modes[:last]) if last else None
    return {"parity":p,"largest_certified":last,"results":report,"bands":band_info,"numerical_audit":independent,
            "arithmetic_exact_quadrature":qinfo,"primitive_precisions":bits,
            "Hankel_rank":rank,"digamma_order":order,"digamma_cross_norm_upper":upper(eps),"critical":diag}


def main():
    parser=ArgumentParser(description=__doc__)
    for name in ("s37","s41","s42","out"):
        parser.add_argument(f"--{name}",type=Path,required=True)
    parser.add_argument("--targets",type=int,nargs="+",default=list(GATE_TARGETS))
    parser.add_argument("--bits",type=int,default=768)
    parser.add_argument("--gate-file",type=Path)
    args=parser.parse_args()
    targets=tuple(args.targets)
    if targets not in (GATE_TARGETS,(40,),(40,48),(40,48,64)):
        raise ValueError("use the ordered S42 gate or one of the S43 target prefixes")
    authenticate_s37(args.s37)
    authenticate_s41(args.s41)
    archive=authenticate_s42(args.s42)
    if targets!=GATE_TARGETS:
        gate=json.loads(args.gate_file.read_bytes())
        if (gate["base_commit"]!=S42_COMMIT or not gate["structural_gate_passed"]
                or gate["targets"]!=list(GATE_TARGETS)):
            raise ArithmeticError("S42 replay and structural gate required")
    start=monotonic()
    with ctx.workprec(args.bits):
        width,_=inputs(args.s37/"NUMERIA_V186S32/sources/v97-prepared.zip")
        source=json.loads((args.s37/"AUDIT_REPLAY_FULL/results/HYBRID.json").read_bytes())
        d={r["parity"]:endpoint(r["compression_floor_lower"])
           for r in source["positive_compression_candidates"] if r["r"]==1338}
        common=arch_moments(width,2*(2*max(targets)-1),args.bits)
        print(f"shared archimedean moments: {monotonic()-start:.2f}s",flush=True)
        rows=[]
        for p,name in enumerate(("even","odd")):
            ret=sector(width,p,d[name],targets,common,
                       archive["parities"][p]["results"] if targets==GATE_TARGETS else None)
            rows.append(ret)
            print(f"{name} {[(j['head_modes'],j['status'],j.get('Schur_floor_dyadic'),j.get('archived_floor_replayed')) for j in ret['results']]}: {monotonic()-start:.2f}s",flush=True)
    passed=targets==GATE_TARGETS and all(
        all(r["status"]=="certified" and r["archived_floor_replayed"] for r in s["results"])
        and s["largest_certified"]==32 for s in rows)
    args.out.write_text(json.dumps({"schema":"NUMERIA.V186S43.BLOCK_SCHUR.1","base_commit":S42_COMMIT,
        "cut_per_parity":N,"arb_bits":args.bits,"targets":targets,"parities":rows,
        "structural_gate_passed":passed,"L2_certified":False,"L3_certified":False,"RH_certified":False},
        sort_keys=True,separators=(",",":"))+"\n")


if __name__=="__main__":
    main()
