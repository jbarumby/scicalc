"""A directed finite head probe coupled to the same full infinite tail."""
import argparse
from fractions import Fraction as F
import json
from math import comb
from pathlib import Path

from flint import arb, arb_mat, arb_poly, ctx, fmpq

from NUMERIA_V186S31.certify import ball, envelope, inputs, lower, need, poles, upper
from NUMERIA_V186S32.spatial_tail import arch_binet
from AUDIT_REPLAY_FULL.hybrid_tail import certify as certify_diagonal

try:
    from .physical_probes import (
        ACTIVE_TERMS, N, arch_low_pair, arch_tail_residual, coefficients,
        correlation_polynomial, interval_pair, normalization, poles_vector, polynomial,
    )
except ImportError:
    from physical_probes import (
        ACTIVE_TERMS, N, arch_low_pair, arch_tail_residual, coefficients,
        correlation_polynomial, interval_pair, normalization, poles_vector, polynomial,
    )


def translated_polynomial(m, y, sign):
    raw=coefficients(m)
    return [sum((arb(fmpq(raw[j]*comb(j,k),2**m))*(sign*y)**(j-k)
                 for j in range(k,m+1)),arb(0))
            for k in range(m+1)]


def full_spatial_gram(shifts, modes):
    left,right=arb(-1),arb(1)
    pieces=[]
    for y,kappa in shifts:
        pieces.extend([(left,1-y,y,kappa),(-1+y,right,-y,kappa)])
    cuts=[left,right]+[u for y,_ in shifts for u in (1-y,y-1)]
    cuts.sort(key=lambda t:t.mid())
    need(all(x<z for x,z in zip(cuts,cuts[1:])), "shift interval break order")
    cpol=[(low,high,[arb_poly(translated_polynomial(m, y, 1))*kappa
                      * (arb(2*m+1)/2).sqrt() for m in modes])
          for low,high,y,kappa in pieces]
    count=len(modes)
    grams=[arb(0)]*(count**2)
    for low,high in zip(cuts,cuts[1:]):
        mid=(low+high)/2
        active=[arb_poly([]) for _ in modes]
        for a,b,polys in cpol:
            if a<mid<b:
                active=[f+g for f,g in zip(active,polys,strict=True)]
            else:
                need(mid<a or mid>b,"piece support")
        for i,u in enumerate(active):
            for j,v in enumerate(active):
                product=(u*v).integral()
                grams[count*i+j]+=product(high)-product(low)
    return arb_mat(count,count,grams)


def primitive_prefix(width, q, last):
    for bits in (1536,3072,4096,6144):
        with ctx.workprec(bits):
            x=arb(q).log()/ball(width)-1
            ps=[arb(1),x]
            for k in range(1,last+2):
                ps.append(((2*k+1)*x*ps[-1]-k*ps[-2])/(k+1))
            if all(z.is_finite() for z in ps) and ps[-1].rad()<arb((1,-180)):
                integral=[1-x]+[(ps[k-1]-ps[k+1])/(2*k+1) for k in range(1,last+1)]
                return integral,bits
    raise ArithmeticError("Legendre primitive too wide")


def coefficient_rows(width, terms, modes, parity, endpoint):
    degrees=list(range(parity,endpoint+1,2))
    last=degrees[-1]+max(modes)+1
    basis=range(len(modes))
    values=[[arb(0) for _ in basis] for _ in degrees]
    precisions=[]
    for q,prime in terms:
        i0,bits=primitive_prefix(width,q,last)
        precisions.append((q,bits))
        kappa=arb(prime).log()/arb(q).sqrt()
        y=arb(q).log()/ball(width)
        polys=[translated_polynomial(m,y,-1) for m in modes]
        moments=[i0]
        for power in range(1,max(modes)+1):
            row=moments[-1]
            moments.append([row[1]]+[((n+1)*row[n+1]+n*row[n-1])/(2*n+1)
                                    for n in range(1,len(row)-1)])
        coeffs_m=[arb(2*m+1).sqrt() for m in modes]
        for i,n in enumerate(degrees):
            f=arb(2*n+1).sqrt()*kappa
            for j in basis:
                v=sum((u*moments[k][n] for k,u in enumerate(polys[j])),arb(0))
                values[i][j]+=v*f*coeffs_m[j]
    return degrees,values,precisions



def ldl_lower_pivots(matrix, floor):
    n=matrix.nrows()
    d=[]
    l=[[arb(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        pivot=matrix[i,i]-floor-sum((l[i][k]**2*d[k] for k in range(i)),arb(0))
        d.append(pivot)
        if not pivot>0:
            return d
        for j in range(i+1,n):
            l[j][i]=(matrix[j,i]-sum((l[j][k]*l[i][k]*d[k] for k in range(i)),arb(0)))/pivot
    return d


def serialize_matrix(matrix):
    return [[interval_pair(matrix[i,j]) for j in range(matrix.ncols())]
            for i in range(matrix.nrows())]


def power_norm_bound(modes, first_degree):
    """Squared log-kernel tail Gram upper, preserving its dominant direction."""
    ell=[arb(2*m+1).sqrt() for m in modes]
    beta=[arb(m*(m+1)) for m in modes]
    n=arb(first_degree)
    # Squared scalar tail of sqrt(2n+1)/(n(n+1)) telescopes over all degrees.
    psi=1/n**2
    # Residual after extracting w_m from 1/(1-m(m+1)/(n(n+1))).
    residue=psi*sum(((w*b/(n*(n+1)-b))**2 for w,b in zip(ell,beta,strict=True)),arb(0))
    nsmall=len(modes)
    low=arb_mat(nsmall,nsmall,[w*v*psi for w in ell for v in ell])
    young=arb(1)/4096
    return low*(1+young)+arb_mat(nsmall,nsmall,[(1+1/young)*residue if j==k else arb(0)
                                               for j in range(nsmall) for k in range(nsmall)])


def actual_head(width,modes):
    a=ball(width)
    par=modes[0]%2
    h=arb_mat(len(modes),len(modes))
    p=[poles_vector(a,m) for m in modes]
    for i,m in enumerate(modes):
        for j,n in enumerate(modes[i:], start=i):
            s=sum((normalization(m,n)*polynomial(
                   [ball(z) for z in correlation_polynomial(m,n)],arb(q).log()/a)
                   *(2*arb(r).log()/arb(q).sqrt())
                   for q,r in ACTIVE_TERMS),arb(0))
            h[i,j]=h[j,i]=arch_low_pair(width,m,n)-s+2*(-1)**par*p[i]*p[j]
    return h


def tail_floors(width, p, d, rows, frequency):
    if frequency is None:
        return d, d, None
    need(frequency>1338,"higher tail concentration threshold")
    _,_,_,mass,rate=envelope(width,arb(frequency),p,cut=N+rows)
    concentration=(mass*-(-rate*frequency).expm1()).upper()
    zeta=(arch_binet(frequency)-arch_binet(1338)).lower()
    theta=arb(1)/64
    near=(d-zeta*theta).lower()
    far=(d+zeta*(1-(1+1/theta)*concentration)).lower()
    need(zeta>0 and near>0 and far>d, "directed anisotropic tail floors")
    return near,far,{"frequency_threshold":frequency,"extra_spectral_height_lower":lower(zeta),
                    "far_low_frequency_concentration_upper":upper(concentration),
                    "near_floor_lower":lower(near),"far_floor_lower":lower(far),
                    "Young_theta":"1/64"}


def validate(prepared, head_probe_count=3, captured_rows=128, weighted_frequency=None):
    need(2 <= head_probe_count <= 12, "pilot size")
    need(16 <= captured_rows <= 1024, "captured tail rows")
    replay=certify_diagonal(prepared,4096,384)
    with ctx.workprec(384):
        width,_=inputs(prepared)
        a=ball(width)
        shifts=[(arb(q).log()/a,arb(prime).log()/arb(q).sqrt()) for q,prime in ACTIVE_TERMS]
        pole_data,_=poles(width)
        pole_m,pole_e=pole_data["physical_cross_norm_upper_before_head_congruence"]["dyadic"]
        pole_cap=arb((int(pole_m),pole_e))
        results={}
        for p in (0,1):
            m_list=tuple(range(p,p+2*head_probe_count,2))
            nd=len(m_list)
            endpoint=2*N+p+2*(captured_rows-1)
            degrees,coeffs,precisions=coefficient_rows(width,ACTIVE_TERMS,m_list,p,endpoint)
            remaining=full_spatial_gram(shifts,m_list)
            known=arb_mat(nd,nd)
            for n,r in zip(degrees,coeffs,strict=True):
                col=arb_mat(nd,1,r)
                remaining-=col*col.transpose()
                if n>=2*N+p:
                    log=[2*normalization(m,n)/( (n-m)*(n+m+1)) for m in m_list]
                    combined=arb_mat(nd,1,[x-y for x,y in zip(log,r,strict=True)])
                    known+=combined*combined.transpose()
            h=actual_head(width,m_list)
            R=arch_tail_residual(width,p)+pole_cap
            tail=next(row["compression_floor_lower"] for row in replay["positive_compression_candidates"]
                      if row["r"]==1338 and row["parity"]==("even","odd")[p])
            d=arb((int(tail["dyadic"][0]),tail["dyadic"][1]))
            near,far,weighted_partition=tail_floors(width,p,d,captured_rows,weighted_frequency)
            I=arb_mat(nd,nd,[arb(int(i==j)) for i in range(nd) for j in range(nd)])
            asym=power_norm_bound(m_list,endpoint+2)
            all_results=[]
            for y in (F(1,2),F(1,8),F(1,32),F(1,128),F(1,512),F(1,2048)):
                t=ball(y)
                # Both Gram terms keep the directionality of low degrees;
                # the exact partial C preserves cancellation on 128 tail modes.
                g=(known+remaining*(1+t)+asym*(1+1/t))*(1+t)+I*((1+1/t)*R**2)
                if weighted_partition is None:
                    debit=g/d
                else:
                    debit=(known/near+(remaining*(1+t)+asym*(1+1/t))/far)*(1+t)
                    debit+=I*((1+1/t)*R**2/min(near,far))
                schur=h-debit
                for size in range(2,nd+1):
                    trial=arb_mat(size,size,[schur[i,j] for i in range(size) for j in range(size)])
                    pivots=ldl_lower_pivots(trial,arb(0))
                    passed=len(pivots)==size and all(x>0 for x in pivots)
                    all_results.append({"size":size,"young_parameter":str(y),"passed":passed,
                                        "pivot_lowers":[lower(z) for z in pivots],
                                        "L2_certified":False,"L3_certified":False,"RH_certified":False})
            results[str(p)]={
                "H":serialize_matrix(h),
                "captured_C_Gram_before_digamma_residual":serialize_matrix(known),
                "remaining_spatial_cross_Gram":serialize_matrix(remaining),
                "remaining_log_cross_Gram_bound":serialize_matrix(asym),
                "tail_diagonal_floor":tail,
                **({"anisotropic_tail_partition":weighted_partition} if weighted_partition is not None else {}),
                "angular_C_remainder_norm_upper":upper(R),
                "head_modes":list(m_list),"tail_rows_used_in_computational_bound":captured_rows,
                "first_unbinned_tail_degree":endpoint+2,"precision_schedule":dict(precisions),
                "scans":all_results,
            }
        return {"schema":"NUMERIA.V186S37.WEIGHTED_PHYSICAL_INFINITE_TAIL_PILOT.1",
                "cut_per_parity":N,"width_exact":str(width),"parities":results,
                "L2_certified":False,"L3_certified":False,"RH_certified":False}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepared",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--head-probe-count",type=int,default=3)
    parser.add_argument("--tail-probe-rows",type=int,default=128)
    parser.add_argument("--weighted-frequency", type=int)
    args=parser.parse_args()
    args.out.write_text(json.dumps(validate(args.prepared,args.head_probe_count,args.tail_probe_rows,args.weighted_frequency),indent=2,sort_keys=True)+"\n")
