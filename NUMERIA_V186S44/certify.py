"""Extend the authenticated physical Schur pilots in Arb."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
from time import monotonic

from flint import arb,arb_mat,ctx
from NUMERIA_V186S31.certify import ball,inputs,lower,poles,upper
from NUMERIA_V186S37.physical_probes import ACTIVE_TERMS,N
from NUMERIA_V186S37.pilot_congruence import endpoint
from NUMERIA_V186S41.angular import enclosure
from NUMERIA_V186S41.high_arch import corrected_norm
from NUMERIA_V186S41.physical import authenticate as authenticate_s37,prefix,row_norm
from NUMERIA_V186S42.progression import authenticate_s41
from NUMERIA_V186S43.block_schur import blocks_positive,certified_floor
from NUMERIA_V186S43.physical import authenticate_s42,congruence_floor,diagnose_failure
from NUMERIA_V186S43.structural import bands as old_bands,spatial_gram,spatial_rows

from .angular import directional
from .bands import bands
from .checkpoint import pack,unpack
from .moments import components,moments

BASE="0a10582770ff4a0cafc4364d871c51969cff4974"
S43_MANIFEST="e1256bc7342bf7054e1438a9c0a9f01f375a2d09b64c05b3fb3b363058e50146"
NAMES=("arch","translations","pole","arithmetic_far","angular_far","signed_G1","signed_G2")
TARGETS=(64,80,96,112,128,144,160)
FLAGS={"L2_certified":False,"L3_certified":False,"RH_certified":False,
       "full_N1050_schur_certified":False,"historical_S30_operator_identity_certified":False}


def authenticate_s43(root):
    content=(root/"SHA256SUMS").read_bytes()
    if sha256(content).hexdigest()!=S43_MANIFEST:
        raise ArithmeticError("S43 manifest SHA-256 mismatch")
    for line in content.decode().splitlines():
        pin,name=line.split("  ",1)
        if sha256((root/name).read_bytes()).hexdigest()!=pin:
            raise ArithmeticError(f"S43 member SHA-256 mismatch: {name}")
    return json.loads((root/"BLOCK_SCHUR.json").read_bytes())


def assemble(width,p,h,order,rank):
    t0=monotonic()
    modes=list(range(p,p+2*h,2))
    first=2*(N+1024)+p
    shifts=[(arb(q).log()/ball(width),arb(r).log()/arb(q).sqrt()) for q,r in ACTIVE_TERMS]
    common,meta=moments(width,2*modes[-1],reflected=True)
    print(f"parity {p} moments {monotonic()-t0:.2f}s",flush=True)
    arch,A,P=components(width,modes,p,shifts,common)
    print(f"parity {p} head {monotonic()-t0:.2f}s",flush=True)
    gram,quadrature=spatial_gram(shifts,modes)
    print(f"parity {p} spatial Gram {monotonic()-t0:.2f}s",flush=True)
    degrees,rows,bits=spatial_rows(width,ACTIVE_TERMS,modes,p,first-2)
    arithmetic=gram-rows.transpose()*rows
    print(f"parity {p} spatial rows {monotonic()-t0:.2f}s",flush=True)
    exact={}
    if h>N-order:
        from .inverse_power import inverse_power_entries,normalized_entry
        exact=inverse_power_entries(width,p,h,order,cut=N)
        if any(n>=2*(N+512)+p for n,m in exact):
            raise ArithmeticError("inverse-power correction left the first band")
    weights=[arb(2*m+1).sqrt() for m in modes]
    signed=[]
    for i,n in enumerate(degrees[N:],N):
        norm=arb(2*n+1).sqrt()
        for j,m in enumerate(modes):
            val=norm*weights[j]/((n-m)*(n+m+1))-rows[i,j]
            extra=exact.get((n,m))
            signed.append(val if extra is None else val+normalized_entry(n,m,extra))
    if len(signed)!=1024*h:
        raise ArithmeticError("incorrect tail row coverage")
    X=arb_mat(512,h,signed[:512*h])
    Y=arb_mat(512,h,signed[512*h:])
    log=directional(modes,first,rank)
    matrices=dict(zip(NAMES,(arch,A,P,arithmetic,log,X.transpose()*X,Y.transpose()*Y),strict=True))
    if not all(x.is_finite() for M in matrices.values() for x in M.entries()):
        raise ArithmeticError("nonfinite assembled interval")
    return matrices,{"primitive_precisions":bits,"quadrature":quadrature,"moments":meta,
                     "mixed_inverse_power_entries":len(exact)}


def certify(width,p,d,matrices,targets,archived,order):
    arch,A,P,rest,log,X,Y=(matrices[k] for k in NAMES)
    H=arch-A+P
    near,mid,far,meta=bands(width,p,d)
    if not all(x>y for x,y in zip((near,mid,far),old_bands(width,p,d)[:3],strict=True)):
        raise ArithmeticError("simultaneous Loewner improvement not verified")
    pole,_=poles(width)
    cross=endpoint(pole["physical_cross_norm_upper_before_head_congruence"])
    eps=corrected_norm(width,p,order)
    y=arb(1)/64
    nu=arb(1)/256
    G=(1+nu)*(X/near+Y/mid+((1+y)*rest+(1+1/y)*log)/far)
    for i in range(G.nrows()):
        G[i,i]+=(1+1/nu)*(eps+cross)**2/near
    results=[]
    witness=None
    last=0
    for k in targets:
        hk,gk=(prefix(M,k) for M in (H,G))
        test=None
        if k==64:
            rec=next(r for r in archived if r["head_modes"]==64)
            m,e=rec["Schur_floor_dyadic"]
            floor=arb((int(m),e))
            trace=blocks_positive(hk-gk,floor)
            if trace is not None:
                test=floor,trace
        if test is None:
            test=congruence_floor(hk-gk)
        if test is None:
            test=certified_floor(hk-gk)
        if test is None:
            results.append({"head_modes":k,"status":"inconclusive",
                            "diagnosis":diagnose_failure(hk,gk,last)})
            break
        floor,witness=test
        last=k
        physical=min(floor,near)/(1+(row_norm(gk)/near).sqrt())**2
        results.append({"head_modes":k,"status":"certified","Schur_floor_dyadic":enclosure(floor)["lo"],
                        "physical_floor_lower":lower(physical),
                        "method":witness["method"] if isinstance(witness,dict) else "recursive_shifted_Cholesky"})
        print(f"parity {p}, {k} certified at {enclosure(floor)['lo']}",flush=True)
    return {"parity":p,"largest_certified":last,"results":results,"last_witness":witness,
            "bands":meta,"digamma_residue_upper":upper(eps),"pole_cross_upper":upper(cross),**FLAGS}


def main():
    cli=ArgumentParser(description=__doc__)
    for name in ("s37","s41","s42","s43","out"):
        cli.add_argument("--"+name,type=Path,required=True)
    cli.add_argument("--targets",nargs="+",type=int,default=list(TARGETS))
    cli.add_argument("--bits",type=int,default=1536)
    cli.add_argument("--rank",type=int,default=36)
    cli.add_argument("--parity",type=int,choices=(0,1))
    cli.add_argument("--resume-pin")
    args=cli.parse_args()
    if not (args.targets==sorted(set(args.targets)) and 64<=min(args.targets)<=max(args.targets)<=N):
        raise ValueError("expected strictly increasing pilots between 64 and the fixed cut")
    if args.resume_pin and args.parity is None:
        raise ValueError("an authenticated resume pin requires a parity")
    authenticate_s37(args.s37)
    authenticate_s41(args.s41)
    authenticate_s42(args.s42)
    archived=authenticate_s43(args.s43)
    hy=json.loads((args.s37/"AUDIT_REPLAY_FULL/results/HYBRID.json").read_bytes())
    d={r["parity"]:r["compression_floor_lower"]
       for r in hy["positive_compression_candidates"] if r["r"]==1338}
    args.out.mkdir(parents=True,exist_ok=True)
    t0=monotonic()
    with ctx.workprec(args.bits):
        width,_=inputs(args.s37/"NUMERIA_V186S32/sources/v97-prepared.zip")
        h=max(args.targets)
        for p in (range(2) if args.parity is None else (args.parity,)):
            config={"schema":"NUMERIA.S44.2","base":BASE,"parity":p,"cut":N,
                    "head_modes_max":h,"bits":args.bits,"width":str(width),
                    "rank":args.rank,"digamma_order":20}
            path=args.out/f"matrix-{h}-{p}.json.gz"
            if args.resume_pin is None:
                if path.exists():
                    raise FileExistsError("supply the authenticated checkpoint pin to resume")
                mats,meta=assemble(width,p,h,20,args.rank)
                pin=pack(path,config,mats,meta)
                print(f"parity {p} checkpoint {pin} at {monotonic()-t0:.2f}s",flush=True)
            mats,meta,pin=unpack(path,config,NAMES,args.resume_pin)
            row=certify(width,p,endpoint(d[("even","odd")[p]]),mats,args.targets,
                        archived["parities"][p]["results"],20)
            row.update(config=config,assembly=meta,checkpoint_sha256=pin)
            (args.out/f"result-{h}-{p}.json").write_text(json.dumps(row,sort_keys=True)+"\n")
            print(f"parity {p} complete at {monotonic()-t0:.2f}s",flush=True)


if __name__=="__main__":
    main()
