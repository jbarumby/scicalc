"""Directed exact-polynomial Gauss integration for physical tail trial blocks."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path

from flint import arb, arb_mat, ctx

from NUMERIA_V186S31.certify import ball, inputs
from NUMERIA_V186S37.physical_probes import (
    ACTIVE_TERMS, N, arch_log_pair, arch_tail_residual, poles_vector,
)
from NUMERIA_V186S37.weighted_probes import coefficient_rows


@lru_cache(maxsize=8)
def quadrature(order, bits):
    """Positive half of an even Gauss-Legendre rule, at directed precision."""
    if order % 2:
        raise ValueError("even rule required")
    with ctx.workprec(bits):
        pairs = tuple(arb.legendre_p_root(order, k, weight=True)
                      for k in range(order//2))
        if not all(0 < x < 1 and w > 0 for x, w in pairs):
            raise ArithmeticError("invalid Gauss-Legendre weights or nodes")
        return pairs


def legendre_span(x, first, count):
    """Values in one parity, seeded with two directed special-function calls."""
    prev = x.legendre_p(first - 1)
    cur = x.legendre_p(first)
    result = [cur]
    for n in range(first, first + 2*(count - 1)):
        if (n-first) % 48 == 0 and n != first:
            prev = x.legendre_p(n-1)
            cur = x.legendre_p(n)
        prev, cur = cur, ((2*n + 1)*x*cur - n*prev)/(n+1)
        if (n-first) % 2:
            result.append(cur)
    return result


def prime_tail_rows(width, parity, row_count, trial_count, bits):
    """Return the positive-sign arithmetic operator A in W = arch - A + pole.

    The polynomial integrals are exact for this order of quadrature, unlike
    a frequency quadrature applied to the digamma. The balls enclose the
    standard Gauss nodes and weights and all evaluations.
    """
    if not 1 <= trial_count <= row_count <= 512 or parity not in (0,1):
        raise ValueError("invalid tail range")
    first = 2*N+parity
    maxdegree = first+2*(row_count-1)
    order = (maxdegree+2)//2*2
    pairs = quadrature(order,bits)
    halforder = len(pairs)
    with ctx.workprec(bits):
        a = ball(width)
        norm = [(arb(2*n+1)/2).sqrt()
                for n in range(first,first+2*row_count,2)]
        total = arb_mat(row_count,trial_count)
        for q, prime in ACTIVE_TERMS:
            if q==23:
                with ctx.workprec(max(384,bits)):
                    length=1-arb(23).log()/(2*ball(width))
                    if not length>0:
                        raise ArithmeticError("prime 23 overlap sign unresolved")
                    factor=(4*arb(23).log()/arb(23).sqrt()*length).upper()
                # |P_m P_n| <= 1 on the tiny overlap. Keep it as an interval.
                total += arb_mat(row_count,trial_count,[
                    arb(0,(factor*norm[i]*norm[j]).upper())
                    for i in range(row_count) for j in range(trial_count)])
                continue
            mid = arb(q).log()/(2*a)
            halfspan = 1-mid
            if not 0 < mid < 1:
                raise ArithmeticError("invalid overlap with prime translate")
            left,right = [],[]
            for x,w in pairs:
                scale = (halfspan*w).sqrt()
                left += [v*k*scale for v,k in zip(
                    legendre_span(mid-halfspan*x,first,row_count),norm,strict=True)]
                right += [v*k*scale for v,k in zip(
                    legendre_span(mid+halfspan*x,first,row_count),norm,strict=True)]
            L,R = (arb_mat(halforder,row_count,v) for v in (left,right))
            if row_count==trial_count:
                product = L.transpose()*R
                pair = product + product.transpose()
            else:
                lp = arb_mat(halforder,trial_count,
                             [left[i*row_count+j] for i in range(halforder)
                              for j in range(trial_count)])
                rp = arb_mat(halforder,trial_count,
                             [right[i*row_count+j] for i in range(halforder)
                              for j in range(trial_count)])
                pair = L.transpose()*rp + R.transpose()*lp
            total += (2*(-1)**parity*arb(prime).log()/arb(q).sqrt())*pair
        return total,order


def choose_point(trial, exponent=-56):
    """An exact dyadic point selected from the midpoint of a proposal."""
    return arb_mat(trial.nrows(),trial.ncols(),
                   [arb((int((trial[i,j].mid()*arb((1,-exponent))).floor().unique_fmpz()),exponent))
                    for i in range(trial.nrows()) for j in range(trial.ncols())])


def build(width, parity, row_count=16, trial_count=16, head_modes=None):
    """Return physical blocks with the digamma remainder as a separate norm."""
    if head_modes is None:
        head_modes=tuple(range(parity,12+3*parity,2))
    first=2*N+parity
    modes=list(range(first,first+2*row_count,2))
    for bits in (160,256,384,576,896,1408,2304):
        try:
            prime,order=prime_tail_rows(width,parity,row_count,trial_count,bits)
        except ArithmeticError:
            continue
        if all(prime[i,j].is_finite() and prime[i,j].rad()<arb((1,-55))
               for i in range(row_count) for j in range(trial_count)):
            break
    else:
        raise ArithmeticError("polynomial quadrature intervals too wide")
    a=ball(width)
    vp={m:poles_vector(a,m) for m in (*head_modes,*modes)}
    prime_c=coefficient_rows(width,ACTIVE_TERMS,head_modes,parity,modes[-1])[1][-row_count:]
    C=arb_mat(row_count,len(head_modes),[
        arch_log_pair(width,n,m)-prime_c[i][j]+2*(-1)**parity*vp[n]*vp[m]
        for i,n in enumerate(modes) for j,m in enumerate(head_modes)])
    T=arb_mat(row_count,trial_count,[
        arch_log_pair(width,n,m)-prime[i,j]+2*(-1)**parity*vp[n]*vp[m]
        for i,n in enumerate(modes) for j,m in enumerate(modes[:trial_count])])
    B=arb_mat(trial_count,trial_count,[T[i,j] for i in range(trial_count)
                                    for j in range(trial_count)])
    P=arb_mat(trial_count,len(head_modes),[C[i,j] for i in range(trial_count)
                                         for j in range(len(head_modes))])
    X=choose_point(B.solve(P))
    return C,T,X,arch_tail_residual(width,parity),order,bits,modes


if __name__=="__main__":
    import argparse
    import json

    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--prepared",type=Path,required=True)
    cli.add_argument("--parity",type=int,choices=(0,1),required=True)
    cli.add_argument("--rows",type=int,default=16)
    cli.add_argument("--rank",type=int,default=16)
    args=cli.parse_args()
    with ctx.workprec(384):
        width,_=inputs(args.prepared)
        c,t,x,r,order,bits,modes=build(width,args.parity,args.rows,args.rank)
        maxima=lambda m:max((m[i,j].abs_upper() for i in range(m.nrows())
                             for j in range(m.ncols())),default=arb(0))
        z=c-t*x
        print(json.dumps({"parity":args.parity,"rows":args.rows,"trial_rank":args.rank,
                          "gauss_order":order,"gauss_bits":bits,
                          "trial_degrees":modes[:args.rank],
                          "max_abs_X_upper":str(maxima(x)),
                          "max_abs_Y_before_digamma_upper":str(maxima(z)),
                          "arch_digamma_norm":str(r)},indent=2))
