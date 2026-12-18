"""Directed residual Schur pilot for physical Q1050, using pinned S37 recintos."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from flint import arb, arb_mat, ctx

from NUMERIA_V186S31.certify import ball, inputs, lower, need, poles, upper
from NUMERIA_V186S37.extended_congruence import cholesky_diagonal, symmetric_prefix
from NUMERIA_V186S37.physical_probes import ACTIVE_TERMS, arch_log_pair, poles_vector
from NUMERIA_V186S37.pilot_congruence import endpoint
from NUMERIA_V186S37.weighted_probes import coefficient_rows
from .digamma import corrected_arch_tail, leading_arch_correction
from .galerkin import build as galerkin

N=1050
MANIFEST="90da7973246c814551be165d4f78f93a89e64141fb82dccb24e97fec09f255e7"


def authenticate(root):
    manifest=(root/"SHA256SUMS").read_bytes()
    need(sha256(manifest).hexdigest()==MANIFEST,"published S37 manifest pin")
    for line in manifest.decode().splitlines():
        pin,name=line.split("  ",1)
        need(sha256((root/name).read_bytes()).hexdigest()==pin, f"changed S37 member {name}")


def read_ball(record):
    return endpoint(record["lower"]).union(endpoint(record["upper"]))


def eye(n):
    return arb_mat(n,n,[arb(int(i==j)) for i in range(n) for j in range(n)])


def norm_upper(gram):
    return max(sum((gram[i,j].abs_upper() for j in range(gram.ncols())),arb(0)).upper()
               for i in range(gram.nrows()))


def log_gram(modes,first,K=4):
    """Positive rank expansion of the logarithmic tail Gram, with tiny remainder."""
    n=arb(first)
    scale=n*(n+1)
    w=[arb(2*j+1).sqrt() for j in modes]
    ratios=[arb(j*(j+1))/scale for j in modes]
    need(all(0<=q<1 for q in ratios),"geometric expansion outside captured rows")
    size=len(modes)
    out=arb_mat(size,size)
    weights=[arb((1,-3*k)) for k in range(K+1)]
    W=sum(weights,arb(0))
    for k in range(K):
        col=arb_mat(size,1,[wi*ratio**k if k else wi for wi,ratio in zip(w,ratios,strict=True)])
        out+=col*col.transpose()*(W/weights[k]/(n*n))
    # Diagonal Loewner majorant for the error after retaining K separable terms.
    for j, (wi,q) in enumerate(zip(w,ratios,strict=True)):
        r=wi*q**K/(1-q) if q>0 else arb(0)
        out[j,j]+=W/weights[K]*size*r*r/(n*n)
    return out


def encode(mat):
    """Store rigorous endpoints at 100 bits without changing the computation."""
    rows=[]
    with ctx.workprec(100):
        for i in range(mat.nrows()):
            rows.append([{"lo":lower(mat[i,j])["dyadic"],"hi":upper(mat[i,j])["dyadic"]}
                         for j in range(mat.ncols())])
    return rows


def shift_certificate(matrix):
    for bits in range(28,66):
        floor=arb((1,-bits))
        poles=cholesky_diagonal(matrix,floor)
        if poles is not None:
            return {"floor_exact":str(F(1,2**bits)),"cholesky_diagonal_lower":[lower(x) for x in poles]}
    return None


def known_t(probes,trial_modes):
    entries={(min(x["m"],x["n"]),max(x["m"],x["n"])):read_ball(x["physical_Weil"])
             for x in probes["T_probes"]}
    return arb_mat(len(trial_modes),len(trial_modes),
                   [entries[min(i,j),max(i,j)] for i in trial_modes for j in trial_modes])


def certify_sector(width,p,previous,probes):
    k=6+p
    modes=list(range(p,2*k,2))
    pinned=previous["parities"][str(p)]
    need(pinned["head_modes"][:k]==modes,"same physical head")
    H=symmetric_prefix(pinned["H"],k)
    I=eye(k)
    raw_probes=probes["parities"][str(p)]
    trial=[2*N+p,2*N+p+2]
    prior_T=known_t(raw_probes,trial)
    near=endpoint(pinned["anisotropic_tail_partition"]["near_floor_lower"])
    far=endpoint(pinned["anisotropic_tail_partition"]["far_floor_lower"])
    need(0<near<far,"weighted S37 tail lower bounds")
    endpoint_n=pinned["first_unbinned_tail_degree"]
    degrees,coeffs,used=coefficient_rows(width,ACTIVE_TERMS,modes,p,endpoint_n-2)
    A_tail=symmetric_prefix(pinned["remaining_spatial_cross_Gram"],k)
    L_tail=log_gram(modes,endpoint_n)
    pole_info,_=poles(width)
    pole_cross=endpoint(pole_info["physical_cross_norm_upper_before_head_congruence"])
    # Entire corrected arch residual is directed in operator norm. Positive
    # diagonal of the pole on the even side is already in T, not in this charge.
    arch_error=corrected_arch_tail(width,p)
    eps=(arch_error+pole_cross).upper()
    _,Tlog,_,_,gl_order,gl_bits,_=galerkin(width,p,row_count=2,trial_count=2,head_modes=modes)
    v=[poles_vector(ball(width),n) for n in trial]
    Tmain=arb_mat(2,2,[Tlog[i,j]+leading_arch_correction(width,m,n)-2*(-1)**p*v[i]*v[j]
                    for i,m in enumerate(trial) for j,n in enumerate(trial)])
    T0=arb_mat(2,2,[Tmain[i,j]+arb(0,eps) for i in range(2) for j in range(2)])
    need(all(T0[i,j].overlaps(prior_T[i,j]) for i in range(2)
             for j in range(2)), "independent T_Z recintos disagree")
    need(cholesky_diagonal(T0,arb(0)) is not None,"trial inverse invertibility")
    need(eps<arb("1.0001e-12"),"Bernoulli removal resolved the arch bound")
    Z=arb_mat(2,k)
    captured=arb_mat(k,k)
    for n,row in zip(degrees,coeffs,strict=True):
        if n<2*N+p:
            continue
        v=[arch_log_pair(width,m,n)-a for m,a in zip(modes,row,strict=True)]
        if n in trial:
            idx=trial.index(n)
            for j,c in enumerate(v):
                Z[idx,j]=c
        else:
            col=arb_mat(k,1,v)
            captured+=col*col.transpose()
    gramZ=Z.transpose()*Z
    # Compare at common n0 and the original near/far floors. The
    # log/translation remainder is combined only on the unbinned tail.
    t=ball(F(1,8))
    L0=captured/near+((1+t)*A_tail+(1+1/t)*L_tail)/far
    nu=ball(F(1,128))
    direct=(1+nu)*(L0+gramZ/near)+I*((1+1/nu)*eps*eps/near)
    strict_direct=shift_certificate(H-direct)
    physical_cross=(far*norm_upper(direct)).sqrt().upper()
    C0=arb_mat(2,k,[Z[i,j]+arb(0,eps) for i in range(2) for j in range(k)])
    # ||Q_rest T Z|| <= sqrt(r) + c_trans + epsilon_arch + pole. Each
    # off-diagonal LOG column has squared norm <= pi^2/12 < 1.
    # The older full digamma/log error is adequate here, on the trial columns.
    gamma=ball(F("4.702518"))+arb(2).sqrt()+arb("0.00000200001")+arch_error
    trial_mid=Tmain.mid().solve(Z.mid()).mid()
    records=[]
    best=None
    delta=ball(F(1,256))
    for eta_rat,damping in product((F(1,8),F(1,32),F(1,128),F(1,512)),
                                   (F(1),F(1,2),F(1,4),F(1,8),F(1,16),F(1,64),F(1,256))):
        X=arb_mat(2,k,[(trial_mid[i,j]*ball(damping)).mid() for i in range(2) for j in range(k)])
        Y0=Z-Tmain*X
        XX=X.transpose()*X
        eta=ball(eta_rat)
        central=Y0.transpose()*Y0/near+L0*(1+eta)+XX*((1+1/eta)*gamma*gamma/near)
        loss=central*(1+nu)+(I+XX)*((1+1/nu)*eps*eps/near)
        quadratic=Z.transpose()*X+X.transpose()*Z-X.transpose()*Tmain*X
        quadratic+=(I*delta+XX*(1+1/delta))*eps
        found=shift_certificate(H-quadratic-loss)
        records.append({"damping":str(damping),"young_residual":str(eta_rat),
                        "floor_exact":found["floor_exact"] if found else None})
        if found is not None and (best is None or
           F(found["floor_exact"])>F(best["certificate"]["floor_exact"])):
            actual_YZ=arb_mat(2,k,[Y0[i,j]+arb(0,(eps*(1+XX[j,j]).sqrt()).upper())
                                  for i in range(2) for j in range(k)])
            best={"damping":str(damping),"young_residual":str(eta_rat),"certificate":found,
                  "X_dyadic":[[[str(x),int(y)] for x,y in
                        (X[i,j].man_exp() for j in range(k))] for i in range(2)],
                  "Y_Z_interval":encode(actual_YZ),"Y_inverse_Y_upper_matrix":encode(loss),
                  "variational_term":encode(quadratic)}
    need(best is not None,"residual pilot inconclusive")
    sigma=ball(F(best["certificate"]["floor_exact"]))
    best["physical_pilot_floor_lower"]=lower(min(sigma,near)/(1+physical_cross/near)**2)
    return {"parity":["even","odd"][p],"head_degrees":modes,"trial_tail_degrees":trial,
            "captured_tail_rows":pinned["tail_rows_used_in_computational_bound"],
            "direct_without_trial":strict_direct,"residual_scans":records,"best_residual":best,
            "polynomial_GL_order":gl_order,"polynomial_GL_bits":gl_bits,
            "trial_T_interval":encode(T0),"trial_C_interval":encode(C0),
            "corrected_arch_and_pole_cross_norm_upper":upper(eps),
            "trial_T_rest_cross_norm_upper":upper(gamma),
            "legendre_primitive_precisions":dict(used)}


def certify(root):
    authenticate(root)
    data=root/"NUMERIA_V186S37/evidence"
    an=json.loads((data/"ANISOTROPIC.json").read_bytes())
    probes=json.loads((data/"PHYSICAL_PROBES.json").read_bytes())
    with ctx.workprec(384):
        a,_=inputs(root/"NUMERIA_V186S32/sources/v97-prepared.zip")
        need(N==an["cut_per_parity"]==probes["cut_per_parity"] and
             a==F(an["width_exact"])==F(probes["width_exact"]),"S37 width or cut mismatch")
        rows=[certify_sector(a,p,an,probes) for p in (0,1)]
    return {"schema":"NUMERIA.V186S38.PHYSICAL_RESIDUAL.1","N_per_parity":N,"width_exact":str(a),
            "arb_bits":384,"records":rows,"whole_N1050_schur_certified":False,
            "L2_certified":False,"L3_certified":False,"RH_certified":False}


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--s37-root",type=Path,required=True)
    ns=ap.parse_args()
    print(json.dumps(certify(ns.s37_root),sort_keys=True,separators=(",",":")))
