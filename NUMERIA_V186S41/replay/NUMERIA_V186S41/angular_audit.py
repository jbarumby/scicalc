"""Emit the independently checkable angular certificates for N=1050."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from flint import arb, arb_mat, ctx

from .angular import ball, enclosure, endpoint, gauss_pair, loewner, moments, need


def encode(matrix):
    return [[enclosure(matrix[i,j]) for j in range(matrix.ncols())]
            for i in range(matrix.nrows())]


def controls(out,bits):
    sylvester=[]
    hankel=[]
    bounds=[]
    with ctx.workprec(bits):
        for p in (0,1):
            first=4148+p
            head=list(range(p,p+32,2))
            scalar,directional,meta=loewner(head,first,rank=8,eta=F(1,128))
            vals,_,scale=moments(first,3)
            q=F(meta['q_exact'])
            unweighted=(arb(2*first+1)/arb(scale)**2).lower()
            sylvester.append({"parity":p,"N":1050,"captured_tail_rows":1024,
                              "first_uncaptured_degree":first,"q_exact":str(q),
                              "A_inverse_norm_exact":str(F(1,scale)),
                              "A_inverse_u_norm_squared":meta["U_norm_squared"],
                              "A_inverse_u_nonzero_lower":endpoint(unweighted),
                              "u_in_l2":False,"regularized_rhs_bounded":True,
                              "Neumann_contraction":q<1})
            hankel.append({"parity":p,"scale":scale,
                           "moments_normalized":meta["normalized_moments"],
                           "Hankel_point_upper_normalized":meta["normalized_Hankel_point_Loewner_upper"],
                           "Gaussian_two_node":gauss_pair(vals)})
            rs=meta['scalar_residual_squared_upper']
            scalar_res=arb((int(rs[0]),rs[1]))
            diag=[arb((int(x[0]),x[1])) for x in meta['directional_residual_squared_upper']]
            need(all(0<=x<=scalar_res for x in diag),"anisotropic residual comparison")
            # Exact positive omitted cross term for one coordinate in a
            # rank-two geometric truncation. This requires no historical file.
            m=p+2
            off=2*arb(2*m+1)*ball(F(m*(m+1),scale))*vals[1]
            need(off>0,"cross-term omission counterexample")
            bounds.append({"parity":p,"rank":8,"eta_exact":meta["eta_exact"],
                           "scalar_residual_squared_upper":rs,
                           "scalar_residual_norm_upper":endpoint(scalar_res.sqrt().upper()),
                           "directional_residual_squared_upper":meta["directional_residual_squared_upper"],
                           "directional_is_below_scalar":True,
                           "rank_two_cross_term_omission_diagonal_m":m,
                           "omitted_cross_contribution":enclosure(off),
                           "scalar_majorant":encode(scalar),
                           "anisotropic_majorant":encode(directional)})
    for name,data in (("SYLVESTER_CORRECTED",sylvester),("HANKEL_ANGULAR",hankel),("LOEWNER_CORRECTED",bounds)):
        (out/f"{name}.json").write_text(json.dumps({"schema":f"NUMERIA.V186S41.{name}.1",
              "arb_bits":bits,"N_per_parity":1050,"records":data,
              "L2_certified":False,"L3_certified":False,"RH_certified":False},
              separators=(",",":"),sort_keys=True)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--bits",type=int,default=512)
    args=p.parse_args()
    controls(args.out,args.bits)
