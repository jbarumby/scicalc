"""Independent shifted Cholesky for the frequency-weighted Schur pilot."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from flint import arb, arb_mat, ctx

from NUMERIA_V186S31.certify import ball, lower, need, upper
from .pilot_congruence import endpoint


def symmetric_prefix(rows, size):
    need(len(rows)>=size and all(len(row)>=size for row in rows[:size]), "Gram dimensions")
    matrix=arb_mat(size,size)
    for j in range(size):
        for k in range(j,size):
            a=endpoint(rows[j][k]["lower"]).union(endpoint(rows[j][k]["upper"]))
            b=endpoint(rows[k][j]["lower"]).union(endpoint(rows[k][j]["upper"]))
            need(a.overlaps(b),"symmetric bounds")
            matrix[j,k]=matrix[k,j]=a.intersection(b)
    return matrix


def cholesky_diagonal(matrix, shift):
    n=matrix.nrows()
    L=[[arb(0) for _ in range(n)] for _ in range(n)]
    diagonal=[]
    for j in range(n):
        d=matrix[j,j]-shift-sum((L[j][k]*L[j][k] for k in range(j)),arb(0))
        if not d>0:
            return None
        L[j][j]=d.sqrt()
        diagonal.append(L[j][j])
        for k in range(j+1,n):
            L[k][j]=(matrix[k,j]-sum((L[k][i]*L[j][i] for i in range(j)),arb(0)))/L[j][j]
    return diagonal


def data_block(record,n):
    H,C,A,L=(symmetric_prefix(record[key],n) for key in
             ("H","captured_C_Gram_before_digamma_residual","remaining_spatial_cross_Gram",
              "remaining_log_cross_Gram_bound"))
    r=endpoint(record["angular_C_remainder_norm_upper"])
    d=endpoint(record["tail_diagonal_floor"])
    partition=record["anisotropic_tail_partition"]
    near=endpoint(partition["near_floor_lower"])
    far=endpoint(partition["far_floor_lower"])
    need(0<near<=d<far and r>=0, "directed weighted floors")
    I=arb_mat(n,n,[arb(int(i==j)) for i in range(n) for j in range(n)])
    return H,C,A,L,r,d,near,far,I


def certify(path):
    data=json.loads(path.read_bytes())
    need(data["cut_per_parity"]==1050 and data["L3_certified"] is False,"pilot scope")
    results=[]
    with ctx.workprec(384):
        for p,rec in sorted(data["parities"].items()):
            size=max(row["size"] for row in rec["scans"] if row["passed"])
            H,C,A,L,r,d,near,far,I=data_block(rec,size)
            trials=[]
            for t_str in ("1/2","1/8","1/32","1/128","1/512","1/2048"):
                t=ball(F(t_str))
                remainder=(1+t)*A+(1+1/t)*L
                loss=(1+t)*(C/near+remainder/far)+I*((1+1/t)*r*r/near)
                S=H-loss
                for exponent in range(12,37):
                    s=arb((1,-exponent))
                    pivots=cholesky_diagonal(S,s)
                    if pivots is not None:
                        G=(C+remainder)*(1+t)+I*((1+1/t)*r*r)
                        norm=max(sum((G[i,j].abs_upper() for j in range(size)),arb(0)).upper()
                                 for i in range(size))
                        conditioning=(1+norm.sqrt()/d).upper()
                        floor=(min(s,d)/conditioning**2).lower()
                        need(floor>0,"coercive congruence for full tail and selected modes")
                        trials.append({"young_parameter":t_str,
                                       "Schur_floor_exact":str(F(1,2**exponent)),
                                       "Cholesky_diagonal_lowers":[lower(x) for x in pivots],
                                       "physical_pilot_floor_lower":lower(floor),
                                       "cross_norm_squared_upper":upper(norm),
                                       "congruence_inverse_norm_upper":upper(conditioning)})
                        break
            need(bool(trials),"directed shifted Cholesky")
            best=max(trials,key=lambda x:F(x["Schur_floor_exact"]))
            head_only=cholesky_diagonal(symmetric_prefix(rec["H"],len(rec["head_modes"])),arb(0))
            results.append({"parity":("even","odd")[int(p)],"head_modes":rec["head_modes"][:size],
                            "largest_certified_pilot_head":size,"best":best,"trials":trials,
                            "larger_uncoupled_head_test_modes":rec["head_modes"],
                            "larger_head_positive_without_infinite_cross":head_only is not None})
    return {"schema":"NUMERIA.V186S37.ANISOTROPIC_INFINITE_PILOT.1",
            "cut_per_parity":1050,"precision_bits":384,"records":results,
            "full_N1050_schur_certified":False,
            "L2_certified":False,"L3_certified":False,"RH_certified":False}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("anisotropic",type=Path)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    args.out.write_text(json.dumps(certify(args.anisotropic),sort_keys=True,indent=2)+"\n")
