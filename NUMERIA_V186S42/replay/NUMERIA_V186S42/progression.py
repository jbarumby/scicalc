"""Progressive physical Schur checkpoints from the authenticated S41."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from time import monotonic

from flint import acb, arb, arb_mat, ctx

from NUMERIA_V186S31.certify import ball, inputs, lower, poles, upper
from NUMERIA_V186S37.extended_congruence import cholesky_diagonal
from NUMERIA_V186S37.physical_probes import ACTIVE_TERMS, N, arch_log_pair, normalization, poles_vector, polynomial
from NUMERIA_V186S37.pilot_congruence import endpoint
from NUMERIA_V186S37.weighted_probes import coefficient_rows, full_spatial_gram, tail_floors
from NUMERIA_V186S41.angular import loewner, enclosure
from NUMERIA_V186S41.high_arch import corrected_norm
from NUMERIA_V186S41.physical import authenticate as authenticate_s37, prefix, row_norm, critical

from .correlation import correlation

CAPTURE=1024
ORDER=12
S41_MANIFEST="39dd216587b607afbeb4b05ce32636f3fe7d3b129cdf08fc884bacf09273dcfa"


def authenticate_s41(root):
    manifest=(root/"SHA256SUMS").read_bytes()
    if sha256(manifest).hexdigest()!=S41_MANIFEST:
        raise ArithmeticError("S41 manifest mismatch")
    for row in manifest.decode().splitlines():
        pin,name=row.split("  ",1)
        if sha256((root/name).read_bytes()).hexdigest()!=pin:
            raise ArithmeticError(f"S41 member mismatch: {name}")


def head(width,modes,p,shifts):
    a=ball(width)
    k=len(modes)
    H=arb_mat(k,k)
    vp=[poles_vector(a,n) for n in modes]
    edge=(-a).exp()
    diag=(arb(1)/4).digamma()-arb.pi().log()+2*(edge.atanh()+edge.atan())
    tol=arb((1,-ctx.prec+24))
    for i,m in enumerate(modes):
        for j in range(i,k):
            n=modes[j]
            coeff=correlation(m,n)
            d=int(m==n)
            if coeff[0]!=F(2*d,2*m+1):
                raise ArithmeticError("contact orthogonality or normalization")
            base=[ball(w) for w in coeff]
            norm=normalization(m,n)
            regular=[-b*norm for b in base[1:]]
            def f(y,_analytic):
                z=a*y
                return polynomial(regular,y)*(z/2).exp()/(acb(0,1)*z).sinc()
            arch=acb.integral(f,0,2,rel_tol=tol,abs_tol=tol).real+d*diag
            spatial=2*norm*sum(c*polynomial(base,y) for y,c in shifts)
            val=arch-spatial+2*(-1)**p*vp[i]*vp[j]
            if not val.is_finite():
                raise ArithmeticError("nonfinite physical head enclosure")
            H[i,j]=H[j,i]=val
    return H


def shifted(M):
    good=384
    if cholesky_diagonal(M,arb((1,-good))) is None:
        return None
    bad=-1
    while good-bad>1:
        mid=(good+bad)//2
        if cholesky_diagonal(M,arb((1,-mid))) is None:
            bad=mid
        else:
            good=mid
    floor=arb((1,-good))
    return floor,cholesky_diagonal(M,floor)


def sector(width,p,tail,targets,moments_rank):
    h=max(targets)
    modes=list(range(p,p+2*h,2))
    first=2*(N+CAPTURE)+p
    if N!=1050 or modes[-1]+2*ORDER>=2*N+p:
        raise ArithmeticError("fixed cut or inverse-power cross clearance")
    a=ball(width)
    shifts=[(arb(q).log()/a,arb(r).log()/arb(q).sqrt()) for q,r in ACTIVE_TERMS]
    H=head(width,modes,p,shifts)
    spatial=full_spatial_gram(shifts,modes)
    captured=arb_mat(h,h)
    degrees, coeff, used=coefficient_rows(width,ACTIVE_TERMS,modes,p,first-2)
    for n,row in zip(degrees,coeff,strict=True):
        col=arb_mat(h,1,row)
        spatial-=col*col.transpose()
        if n>=2*N+p:
            col=arb_mat(h,1,[arch_log_pair(width,m,n)-c for m,c in zip(modes,row,strict=True)])
            captured+=col*col.transpose()
    _,log,_=loewner(modes,first,rank=moments_rank,eta=F(1,64))
    pole,_=poles(width)
    pole_norm=endpoint(pole["physical_cross_norm_upper_before_head_congruence"])
    eps=corrected_norm(width,p,ORDER)
    near,far,_=tail_floors(width,p,tail,CAPTURE,2500)
    I=arb_mat(h,h,[int(i==j) for i in range(h) for j in range(h)])
    nu=arb(1)/256
    err=I*((1+1/nu)*(eps+pole_norm)**2/near)
    candidates=[]
    for weight in (F(1,64), F(1,16), F(1,4), F(1,256)):
        y=ball(weight)
        G=(1+nu)*(captured/near+((1+y)*spatial+(1+1/y)*log)/far)+err
        candidates.append((weight,G))
    results=[]
    for k in targets:
        hk=prefix(H,k)
        best=None
        for weight,G in candidates:
            g=prefix(G,k)
            trial=shifted(hk-g)
            if trial is None:
                continue
            s,d=trial
            if best is None or s>best[0]:
                best=(s,d,weight,g)
        if best is None:
            results.append({"head_modes":k,"status":"inconclusive",
                            "isolated_head_shifted_test":shifted(hk) is not None})
            continue
        s,diag,weight,g=best
        v=min(s,near)/(1+(far*row_norm(g)).sqrt()/near)**2
        results.append({"head_modes":k,"status":"certified","Schur_floor_dyadic":enclosure(s)["lo"],
                        "physical_floor_lower":lower(v),"Young_weight":str(weight),
                        "shifted_Cholesky_diagonal_lowers":[lower(t) for t in diag]})
    largest=max((x["head_modes"] for x in results if x["status"]=="certified"),default=0)
    conditioned=None
    if largest:
        weight=F(next(x["Young_weight"] for x in results if x["head_modes"]==largest))
        g=next(G for w,G in candidates if w==weight)
        try:
            conditioned=critical(prefix(H-g,largest))
        except ArithmeticError:
            conditioned={"status":"inconclusive_dyadic_preconditioning","size":largest}
    return {"parity":p,"results":results,"largest_certified":largest,"critical":conditioned,
            "archimedean_cross_remainder":upper(eps),"primitive_precisions":dict(used)}


def certify(s37,s41,targets,bits,rank):
    authenticate_s37(s37)
    authenticate_s41(s41)
    if not targets or not all(16<=n<=40 for n in targets):
        raise ValueError("targets outside progressive pilot range")
    start=monotonic()
    with ctx.workprec(bits):
        a,_=inputs(s37/"NUMERIA_V186S32/sources/v97-prepared.zip")
        hybrid=json.loads((s37/"AUDIT_REPLAY_FULL/results/HYBRID.json").read_bytes())
        d={r["parity"]:endpoint(r["compression_floor_lower"])
           for r in hybrid["positive_compression_candidates"] if r["r"]==1338}
        rows=[]
        for p,name in enumerate(("even","odd")):
            r=sector(a,p,d[name],sorted(set(targets)),rank)
            rows.append(r)
            print(f"{name} checkpoints {[x['status'] for x in r['results']]} at {monotonic()-start:.2f}s",flush=True)
    return {"schema":"NUMERIA.V186S42.PHYSICAL_PROGRESSION.1",
            "cut_per_parity":1050,"arb_bits":bits,"Hankel_rank":rank,
            "S41_source_commit":"b4a40e0668c76b93ca82349c0ff4ed1da9c7ed38","parities":rows,
            "full_N1050_schur_certified":False,"L2_certified":False,"L3_certified":False,"RH_certified":False}


if __name__=="__main__":
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("--s37-root",type=Path,required=True)
    cli.add_argument("--s41-root",type=Path,required=True)
    cli.add_argument("--targets",type=int,nargs="+",default=[16,20,24,28,32])
    cli.add_argument("--bits",type=int,default=768)
    cli.add_argument("--rank",type=int,default=10)
    cli.add_argument("--out",type=Path,required=True)
    args=cli.parse_args()
    cert=certify(args.s37_root,args.s41_root,args.targets,args.bits,args.rank)
    args.out.write_text(json.dumps(cert,sort_keys=True,separators=(",",":"))+"\n")
