"""Corrected-angular physical pilots at N=1050."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from flint import acb, arb, arb_mat, ctx
from NUMERIA_V186S31.certify import ball, inputs, lower, poles, upper
from NUMERIA_V186S37.extended_congruence import cholesky_diagonal
from NUMERIA_V186S37.physical_probes import (
    ACTIVE_TERMS, N, arch_log_pair, correlation_polynomial, normalization, poles_vector, polynomial,
)
from NUMERIA_V186S37.pilot_congruence import endpoint
from NUMERIA_V186S37.weighted_probes import coefficient_rows, full_spatial_gram, tail_floors
from .angular import loewner, enclosure
from .high_arch import corrected_norm, expansion

MANIFEST = "90da7973246c814551be165d4f78f93a89e64141fb82dccb24e97fec09f255e7"
TARGETS = (10, 11, 12, 16)
CAPTURE = 1024
ORDER = 12


def authenticate(root):
    manifest = (root/"SHA256SUMS").read_bytes()
    if sha256(manifest).hexdigest() != MANIFEST:
        raise ArithmeticError("S37 manifest not authenticated")
    for line in manifest.decode().splitlines():
        pin, name = line.split("  ",1)
        if sha256((root/name).read_bytes()).hexdigest() != pin:
            raise ArithmeticError(f"changed S37 member {name}")


def arch(width,m,n):
    delta = int(m == n)
    a = ball(width)
    norm = normalization(m,n)
    terms = correlation_polynomial(m,n)
    if terms[0] != F(2*delta,2*m+1):
        raise ArithmeticError("Legendre normalization mismatch")
    coeff = [ball(-c)*norm for c in terms[1:]]

    def integrand(y,analytic):
        z = a*y
        return polynomial(coeff,y)*(z/2).exp()/(acb(0,1)*z).sinc()

    tol = arb((1,-ctx.prec+24))
    out = acb.integral(integrand,0,2,rel_tol=tol,abs_tol=tol)
    if not out.is_finite():
        raise ArithmeticError("archimedean head integral")
    edge = (-a).exp()
    alpha0 = (arb(1)/4).digamma()-arb.pi().log()
    return out.real+delta*(alpha0+2*edge.atanh()+2*edge.atan())


def physical_head(width,modes,p,shifts):
    k = len(modes)
    a = ball(width)
    h = arb_mat(k,k)
    vp = [poles_vector(a,m) for m in modes]
    for i,m in enumerate(modes):
        for j in range(i,k):
            n = modes[j]
            poly = [ball(v) for v in correlation_polynomial(m,n)]
            shift = 2*normalization(m,n)*sum(c*polynomial(poly,y) for y,c in shifts)
            h[i,j] = h[j,i] = arch(width,m,n)-shift+2*(-1)**p*vp[i]*vp[j]
    return h


def prefix(mat,k):
    return arb_mat(k,k,[mat[i,j] for i in range(k) for j in range(k)])


def shifted(matrix):
    """Return a directed floor, rather than interpreting a pivot as a floor."""
    high = 256
    if cholesky_diagonal(matrix,arb((1,-high))) is None:
        return None
    low = -1
    while high-low > 1:
        mid = (high+low)//2
        if cholesky_diagonal(matrix,arb((1,-mid))) is not None:
            high = mid
        else:
            low = mid
    t = arb((1,-high))
    return t, cholesky_diagonal(matrix,t)


def row_norm(mat):
    n = mat.nrows()
    return max(sum((mat[i,j].abs_upper() for j in range(n)),arb(0)).upper() for i in range(n))


def critical(matrix):
    """Use midpoint factors solely to propose a dyadic congruence."""
    n = matrix.nrows()
    center = matrix.mid()
    C = arb_mat(n,n)
    for i in range(n):
        d = center[i,i]-sum((C[i,j]*C[i,j] for j in range(i)),arb(0))
        if not d > 0:
            raise ArithmeticError("midpoint proposal not positive")
        C[i,i] = d.sqrt().mid()
        for k in range(i+1,n):
            a = center[k,i]-sum((C[k,j]*C[i,j] for j in range(i)),arb(0))
            C[k,i] = (a/C[i,i]).mid()
    proposal = C.transpose().inv().mid()
    X = arb_mat(n,n,[proposal[i,j] if i<=j else arb(0) for i in range(n) for j in range(n)])
    if any(X[i,i].is_zero() for i in range(n)):
        raise ArithmeticError("singular proposal")
    M = X.transpose()*matrix*X
    worst = min((M[i,i]-sum((M[i,j].abs_upper() for j in range(n) if i!=j),arb(0))).lower()
                for i in range(n))
    if not worst > 0:
        raise ArithmeticError("directed congruence failed")
    v = arb_mat(n,1,[X[j,n-1] for j in range(n)])
    nr = (v.transpose()*v)[0,0]
    return {"size":n,"positive_congruence_floor_lower":lower(worst),
            "critical_trial_rayleigh":enclosure((v.transpose()*matrix*v)[0,0]/nr),
            "dyadic_trial_direction":[enclosure(X[j,n-1])["lo"] for j in range(n)],
            "dyadic_triangular_preconditioner":[[enclosure(X[i,j])["lo"] for j in range(i,n)]
                                                for i in range(n)]}


def geometric_control(modes,first,rank=8):
    """Valid S38 bound; cross terms are covered by weighted Cauchy–Schwarz."""
    n=arb(first)
    scale=n*(n+1)
    w=[arb(2*j+1).sqrt() for j in modes]
    ratio=[arb(j*(j+1))/scale for j in modes]
    if not all(0<=q<1 for q in ratio):
        raise ArithmeticError("geometric control spectral separation")
    size=len(modes)
    g=arb_mat(size,size)
    weight=[arb((1,-3*k)) for k in range(rank+1)]
    tot=sum(weight,arb(0))
    for k in range(rank):
        col=arb_mat(size,1,[u*q**k if k else u for u,q in zip(w,ratio,strict=True)])
        g+=col*col.transpose()*(tot/weight[k]/n**2)
    for j,(u,q) in enumerate(zip(w,ratio,strict=True)):
        r=u*q**rank/(1-q) if q>0 else arb(0)
        g[j,j]+=tot/weight[rank]*size*r*r/n**2
    return g


def sector(width,p,tail,targets):
    k = max(targets)
    modes = list(range(p,p+2*k,2))
    first = 2*(N+CAPTURE)+p
    if N != 1050 or modes[-1]+2*ORDER >= 2*N+p:
        raise ArithmeticError("inverse-power cross-band cancellation")
    a = ball(width)
    shifts = [(arb(q).log()/a,arb(prime).log()/arb(q).sqrt()) for q,prime in ACTIVE_TERMS]
    spatial = full_spatial_gram(shifts,modes)
    captured = arb_mat(k,k)
    scalar, angular, _ = loewner(modes,first,rank=8,eta=F(1,64))
    degrees, values, used = coefficient_rows(width,ACTIVE_TERMS,modes,p,first-2)
    for n,v in zip(degrees,values,strict=True):
        col = arb_mat(k,1,v)
        spatial -= col*col.transpose()
        if n >= 2*N+p:
            combined = arb_mat(k,1,[arch_log_pair(width,m,n)-x for m,x in zip(modes,v,strict=True)])
            captured += combined*combined.transpose()
    pole,_ = poles(width)
    pole_norm = endpoint(pole["physical_cross_norm_upper_before_head_congruence"])
    eps = corrected_norm(width,p,ORDER)
    near,far,partition = tail_floors(width,p,tail,CAPTURE,2500)
    H = physical_head(width,modes,p,shifts)
    I = arb_mat(k,k,[int(i==j) for i in range(k) for j in range(k)])
    y = arb(1)/64
    nu = arb(1)/256
    err = I*((1+1/nu)*(eps+pole_norm)**2/near)
    main = (1+nu)*(captured/near+(1+y)*spatial/far)+err
    coupled = main+(1+nu)*(1+1/y)*angular/far
    control = main+(1+nu)*(1+1/y)*scalar/far
    old_budget = main+(1+nu)*(1+1/y)*geometric_control(modes,first)/far
    result = []
    for s in targets:
        h, g, simple = prefix(H,s), prefix(coupled,s), prefix(control,s)
        c = shifted(h-g)
        d = shifted(h-simple)
        old = shifted(h-prefix(old_budget,s))
        if c is None:
            raise ArithmeticError(f"pilot {s} inconclusive")
        floor, chol = c
        spectral = min(floor,near)/(1+(far*row_norm(g)).sqrt()/near)**2
        result.append({"modes_per_parity":s,"certified_head_degrees":modes[:s],
                       "cut_per_parity":N,"infinite_tail_coupled":True,
                       "Schur_floor_dyadic":enclosure(floor)["lo"],
                       "S38_geometric_control_floor_dyadic":(enclosure(old[0])["lo"] if old else None),
                       "scalar_angular_control_floor_dyadic":(enclosure(d[0])["lo"] if d else None),
                       "shifted_Cholesky_diagonal_lowers":[lower(x) for x in chol],
                       "physical_congruence_floor_lower":lower(spectral)})
    return {"parity":p,"capture":CAPTURE,"prime_primitive_bits":dict(used),
            "digamma_remainder_upper":upper(eps),"pole_cross_upper":upper(pole_norm),
            "near_floor_lower":lower(near),"far_floor_lower":lower(far),
            "certificates":result,"critical":critical(H-coupled)}


def certify(root):
    authenticate(root)
    prepared = root/"NUMERIA_V186S32/sources/v97-prepared.zip"
    source = json.loads((root/"AUDIT_REPLAY_FULL/results/HYBRID.json").read_bytes())
    failed = []
    for bits in (256,512,1024):
        with ctx.workprec(bits):
            try:
                width,_ = inputs(prepared)
                floors = {r["parity"]:endpoint(r["compression_floor_lower"])
                          for r in source["positive_compression_candidates"] if r["r"]==1338}
                rows = [sector(width,p,floors[s],TARGETS) for p,s in enumerate(("even","odd"))]
            except ArithmeticError as exc:
                failed.append({"precision":bits,"reason":str(exc)})
                continue
            coeff,const = expansion(ORDER)
            return rows,{"precision_bits":bits,"inconclusive_precision_steps":failed,
                         "digamma_order":ORDER,"inverse_even_power_coefficients":[str(x) for x in coeff],
                         "digamma_high_remainder_constant_exact":str(const),"width_exact":str(width)}
    raise ArithmeticError(f"all adaptive precisions inconclusive: {failed}")


if __name__=="__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--s37-root",type=Path,required=True)
    ap.add_argument("--out",type=Path,default=Path(__file__).resolve().parent)
    args = ap.parse_args()
    rows, meta = certify(args.s37_root)
    status = {"L2_certified":False,"L3_certified":False,"RH_certified":False}
    crit = [{"parity":r["parity"],**r.pop("critical")} for r in rows]
    docs = {"SCHUR_CERTIFICATES":{"schema":"NUMERIA.V186S41.PHYSICAL_SCHUR.1","cut_per_parity":N,
                                 **meta,"parities":rows,**status},
            "CRITICAL_DIRECTIONS":{"schema":"NUMERIA.V186S41.CONGRUENCE.1","parities":crit,**status}}
    for n,obj in docs.items():
        (args.out/(n+".json")).write_text(json.dumps(obj,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"precision_bits":meta["precision_bits"],"floors":[{
        "parity":r["parity"],"certificates":[(c["modes_per_parity"],c["Schur_floor_dyadic"],
                     c["physical_congruence_floor_lower"]["decimal_down"]) for c in r["certificates"]]
        } for r in rows]}))
