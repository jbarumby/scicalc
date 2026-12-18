"""Independent directed Sylvester test with a spectral shift on the 3-mode pilot."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from flint import arb, arb_mat, ctx

from NUMERIA_V186S31.certify import ball, lower, need, upper


def endpoint(record):
    mantissa, exponent = record["dyadic"]
    return arb((int(mantissa),exponent))


def symmetric_balls(rows):
    need(len(rows)==3 and all(len(r)==3 for r in rows), "three-mode pilot only")
    matrix = arb_mat(3,3)
    for i in range(3):
        for j in range(i,3):
            x=endpoint(rows[i][j]["lower"]).union(endpoint(rows[i][j]["upper"]))
            y=endpoint(rows[j][i]["lower"]).union(endpoint(rows[j][i]["upper"]))
            need(x.overlaps(y),"symmetric enclosure")
            matrix[i,j]=matrix[j,i]=x.intersection(y)
    return matrix


def minors3(a):
    x,y,z = (a[i,i] for i in range(3))
    b,c,d = a[0,1],a[0,2],a[1,2]
    return x, x*y-b*b, x*y*z+2*b*c*d-x*d*d-y*c*c-z*b*b


def eye3():
    return arb_mat(3,3,[arb(int(i==j)) for i in range(3) for j in range(3)])


def certify(pilot_json):
    raw = json.loads(pilot_json.read_bytes())
    need(raw["cut_per_parity"]==1050 and raw["L3_certified"] is False,"pilot scope")
    reports=[]
    with ctx.workprec(384):
        I=eye3()
        for p,row in sorted(raw["parities"].items()):
            need(row["head_modes"]==[int(p),int(p)+2,int(p)+4], "pilot degrees")
            H=symmetric_balls(row["H"])
            A=symmetric_balls(row["remaining_spatial_cross_Gram"])
            L=symmetric_balls(row["remaining_log_cross_Gram_bound"])
            C=symmetric_balls(row["captured_C_Gram_before_digamma_residual"])
            r=endpoint(row["angular_C_remainder_norm_upper"])
            d=endpoint(row["tail_diagonal_floor"])
            need(d>0 and r>=0, "tail inputs")
            w=ball(F(1,32))
            G=(C+A*(1+w)+L*(1+1/w))*(1+w)+I*((1+1/w)*r*r)
            S=H-G*(1/d)
            for k in range(12,26):
                sigma=arb((1,-k))
                minors=minors3(S-I*sigma)
                if all(m>0 for m in minors):
                    break
            else:
                raise ArithmeticError("no strict shifted Sylvester certificate")
            cross_sq=max(sum((G[i,j].abs_upper() for j in range(3)),arb(0)).upper()
                         for i in range(3))
            congruence_norm=(1+cross_sq.sqrt()/d).upper()
            floor=(min(sigma,d)/congruence_norm**2).lower()
            need(floor>0, "strict infinite pilot congruence")
            reports.append({
                "parity":("even","odd")[int(p)],"head_modes":row["head_modes"],
                "Schur_floor_exact":str(F(1,2**k)),
                "positive_leading_minors_after_shift":[lower(q) for q in minors],
                "cross_norm_squared_upper":upper(cross_sq),
                "congruence_inverse_norm_upper":upper(congruence_norm),
                "infinite_pilot_compression_lower":lower(floor),
                "method":"shifted Sylvester plus exact block congruence",
            })
    return {"schema":"NUMERIA.V186S37.INFINITE_PILOT_CONGRUENCE.1",
            "cut_per_parity":1050,"precision_bits":384,"young_parameter":"1/32",
            "records":reports,"infinite_three_mode_pilot_certified":True,
            "full_N1050_schur_certified":False,
            "L2_certified":False,"L3_certified":False,"RH_certified":False}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("weighted_probes", type=Path)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    args.out.write_text(json.dumps(certify(args.weighted_probes),sort_keys=True,indent=2)+"\n")
