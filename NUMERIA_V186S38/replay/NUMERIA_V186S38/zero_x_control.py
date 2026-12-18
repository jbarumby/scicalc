"""Rigorous zero-trial control for the two S38 pilots from the pinned S37 Gram."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, arb_mat, ctx

from NUMERIA_V186S31.certify import lower, poles, upper
from NUMERIA_V186S37.extended_congruence import cholesky_diagonal, data_block
from NUMERIA_V186S37.pilot_congruence import endpoint

try:
    from .digamma import corrected_arch_tail
except ImportError:
    from digamma import corrected_arch_tail

GRAM_SHA = "78ad47c48f668e8afbf62defb139025f9870978ae38f69170362eb61e8194605"


def rank_two_log_bound(modes, first_degree, identity):
    """Uncaptured log Gram via the first two inverse-degree moments."""
    weights = [arb(2*m+1).sqrt() for m in modes]
    beta = [m*(m+1) for m in modes]
    n = arb(first_degree)
    D = n*(n+1)
    if not all(D > b for b in beta):
        raise ArithmeticError("head modes must lie below uncaptured tail")
    v = arb_mat(len(modes),1,weights)
    v1 = arb_mat(len(modes),1,[a*b for a,b in zip(weights,beta,strict=True)])
    tail2 = sum(((a*b*b / (D*(D-b)))**2
                 for a,b in zip(weights,beta,strict=True)),arb(0))
    G0 = v*v.transpose()/n**2
    G1 = v1*v1.transpose()/(n*D)**2
    G2 = identity*(tail2/n**2)
    return (arb(17)/16)*G0+34*(G1+G2)


def certify(path):
    raw=path.read_bytes()
    if sha256(raw).hexdigest()!=GRAM_SHA:
        raise ArithmeticError("S37 anisotropic Gram SHA-256 mismatch")
    data=json.loads(raw)
    if data["cut_per_parity"]!=1050:
        raise ArithmeticError("S38 cut must equal S37")
    results=[]
    with ctx.workprec(384):
        width=F(data["width_exact"])
        pole=endpoint(poles(width)[0]["physical_cross_norm_upper_before_head_congruence"])
        for p in (0,1):
            row=data["parities"][str(p)]
            size=6+p
            modes=row["head_modes"][:size]
            H,C,A,L,r,d,near,far,I=data_block(row,size)
            corrected=(corrected_arch_tail(width,p)+pole).upper()
            log_new=rank_two_log_bound(modes,row["first_unbinned_tail_degree"],I)
            trials=[]
            for label,new_l,new_r in (
                ("S37",L,r),("log_rank_two_only",log_new,r),
                ("digamma_only",L,corrected),("both_X_zero",log_new,corrected)
            ):
                trial={"budget":label,"certified":False}
                for y in (arb(1)/2,arb(1)/8,arb(1)/32):
                    tail1=(1+y)*A+(1+1/y)*new_l
                    error=I*((1+1/y)*new_r*new_r)
                    loss=(1+y)*(C/near+tail1/far)+error/near
                    schur=H-loss
                    for exponent in range(30,53):
                        shift=arb((1,-exponent))
                        pivots=cholesky_diagonal(schur,shift)
                        if pivots is None:
                            continue
                        if not trial["certified"] or exponent<trial["Schur_floor_power_of_two_negative"]:
                            Gram=(1+y)*(C+tail1)+error
                            norm=max(sum((Gram[i,k].abs_upper() for k in range(size)),arb(0)).upper()
                                     for i in range(size))
                            full_floor=(min(shift,d)/(1+norm.sqrt()/d)**2).lower()
                            trial={"budget":label,"certified":True,
                                   "Schur_floor_power_of_two_negative":exponent,
                                   "Schur_floor_exact":str(F(1,2**exponent)),
                                   "Cholesky_diagonal_lowers":[lower(v) for v in pivots],
                                   "head_plus_infinite_tail_floor_lower":lower(full_floor)}
                        break
                trials.append(trial)
            if not trials[-1]["certified"]:
                raise ArithmeticError("independent zero-X control did not close")
            results.append({"parity":("even","odd")[p],"head_modes":modes,
                            "corrected_arch_residual_norm_upper":upper(corrected),"trials":trials})
    return {"schema":"NUMERIA.V186S38.ZERO_TRIAL_CONTROL.1",
            "S37_anisotropic_sha256":GRAM_SHA,"cut_per_parity":1050,
            "residual_trial_X":"zero","records":results,
            "full_N1050_schur_certified":False,
            "L2_certified":False,"L3_certified":False,"RH_certified":False}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("anisotropic",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    args.out.write_text(json.dumps(certify(args.anisotropic),sort_keys=True,indent=2)+"\n")
