"""Certify a scalar physical head coupled to the whole N=1050 tail."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from flint import acb, arb, ctx

from NUMERIA_V186S31.certify import (
    N, PRIME_TERMS, ball, envelope, inputs, lower, need, poles, upper,
)
from AUDIT_REPLAY_FULL.hybrid_tail import certify as certify_diagonal

TERMS = PRIME_TERMS + ((23, 23),)


def correlation(a, u, p):
    if p == 0:
        return 1 - u/(2*a)
    return 1 - 3*u/(2*a) + u**3/(4*a**3)


def head_diagonal(width, p):
    with ctx.workprec(192):
        a = ball(width)
        def integrand(u, analytic):
            quot = 1/(2*a) if p == 0 else 3/(2*a)-u**2/(4*a**3)
            sinhc = (acb(0, 1)*u).sinc()
            # If the complex enclosure meets any non-removable pole, the
            # reciprocal returns non-finite for Arb's analyticity test.
            return quot * (u/2).exp()/sinhc

        integral = acb.integral(integrand, 0, 2*a, abs_tol=arb((1, -122))).real
        exp_step = (-4*a).exp()
        tail = sum((4*(-(4*k+1)*a).exp()/(4*k+1) for k in range(32)), arb(0))
        remainder = 4*(-129*a).exp()/(129*(1-exp_step))
        arch = (arb(1)/4).digamma()-arb.pi().log()+integral+tail+arb(0,remainder.upper())
        shift = sum((2*arb(r).log()/arb(q).sqrt()*correlation(a,arb(q).log(),p)
                     for q,r in TERMS), arb(0))
        c = ((2*p+1)/(2*a)).sqrt()
        linear = 4*(a/2).sinh() if p == 0 else 4*(a/2).cosh()-8*(a/2).sinh()/a
        pole = (-1)**p*2*(c*linear)**2
        head = arch - shift + pole
        need(head.is_finite(), "physical head enclosure")
        return head, {"arch_lower": lower(arch), "arch_upper": upper(arch),
                      "shift_lower": lower(shift), "shift_upper": upper(shift),
                      "pole_lower": lower(pole), "pole_upper": upper(pole),
                      "head_lower": lower(head), "head_upper": upper(head)}


def spatial_pieces(width, p):
    a = ball(width)
    c = ((2*p+1)/(2*a)).sqrt()
    left, right = arb(-1), arb(1)
    breaks = [left, right]
    shifts = []
    for q, r in TERMS:
        u = arb(q).log()/a
        weight = c*arb(r).log()/arb(q).sqrt()
        shifts.append((-u, -1+u, right, weight))
        shifts.append((u, left, 1-u, weight))
        breaks.extend([-1+u, 1-u])
    breaks.sort(key=lambda x: x.mid())
    need(all(x<y for x,y in zip(breaks,breaks[1:])), "strict order of prime breaks")
    pieces = []
    for x,y in zip(breaks,breaks[1:]):
        mid = (x+y)/2
        A, B = arb(0), arb(0)
        for u,l,r,w in shifts:
            if l<mid<r:
                if p == 0:
                    A += w
                else:
                    A += u*w
                    B += w
            else:
                need(mid<l or mid>r, "piece membership")
        pieces.append((A,B))
    return a, breaks, pieces


def primitives(x, last):
    if x.is_exact() and (x == 1 or x == -1):
        return [x] + [arb(0)]*last
    P=[arb(1),x]
    for n in range(1,last+1):
        P.append(((2*n+1)*x*P[n]-n*P[n-1])/(n+1))
    return [x]+[(P[n+1]-P[n-1])/(2*n+1) for n in range(1,last+1)]


def spatial_cross(width, p, precision):
    with ctx.workprec(precision):
        a, cuts, pieces = spatial_pieces(width, p)
        whole = arb(0)
        for (x,y),(A,B) in zip(zip(cuts,cuts[1:]),pieces,strict=True):
            whole += a*(A*A*(y-x)+A*B*(y**2-x**2)+B*B*(y*y*y-x*x*x)/3)
        points = [primitives(x,2*N+1) for x in cuts]
        projected = arb(0)
        for n in range(p,2*N,2):
            value = arb(0)
            for (lo,hi),(A,B) in zip(zip(points,points[1:]),pieces,strict=True):
                I = hi[n]-lo[n]
                J = (n+1)*(hi[n+1]-lo[n+1])
                if n:
                    J += n*(hi[n-1]-lo[n-1])
                value += A*I+B*J/(2*n+1)
            projected += (a*(2*n+1)/2)*value*value
        tail = whole-projected
        return tail, {"spatial_shift_norm_squared_upper":upper(whole),
                      "Legendre_head_shift_norm_squared_lower":lower(projected),
                      "spatial_Q_shift_norm_squared_upper":upper(tail)}


def arch_cross(width, p):
    n0=2*N+p
    # Logarithmic Weber–Schafheitlin derivative, squared and summed.
    log_bound = (arb(3*(2*p+1))/(2*(n0-1)**2*(1-1/arb(n0))**2)).sqrt()
    r=arb(1000)
    _,_,_,mass,rate=envelope(width,r,p)
    density=mass*rate
    # alpha is monotone and alpha(1)<0; for t<=1, |alpha-log(t/(2pi))|
    # is bounded by 8-log(t). On [1,1000] the Binet error is below 3.
    from flint import acb
    need((arb(1)/4).digamma()-arb.pi().log()>-6 and
         acb(arb(1)/4,arb(1)/2).digamma().real-arb.pi().log()<0 and
         (2*arb.pi()).log()<2, "low logarithmic error")
    correction=(density*(8**2+2*8+2+9*999)+(2/r**2+1/(3*r))**2).sqrt()
    return log_bound+correction, {"log_arch_cross_norm_upper":upper(log_bound),
                                 "arch_log_correction_cross_norm_upper":upper(correction)}


def validate(prepared):
    hybrid=certify_diagonal(prepared,4096,384)
    with ctx.workprec(384):
        width,_=inputs(prepared)
        pole_data,_=poles(width)
        pole_m,pole_e=pole_data["physical_cross_norm_upper_before_head_congruence"]["dyadic"]
        pole_cap=arb((int(pole_m),pole_e))
        records=[]
        for p in (0,1):
            h,h_data=head_diagonal(width,p)
            for bits in (384,768,1536,3072,4608):
                try:
                    s_sq,s_data=spatial_cross(width,p,bits)
                except ArithmeticError:
                    continue
                if s_sq.is_finite() and s_sq>0 and s_sq.rel_accuracy_bits()>50:
                    break
            else:
                raise ArithmeticError("precision did not resolve spatial residual")
            ac, a_data=arch_cross(width,p)
            c=(s_sq.sqrt().upper()+ac+pole_cap).upper()
            floor_record=next(row["compression_floor_lower"]
                              for row in hybrid["positive_compression_candidates"]
                              if row["r"]==1338 and row["parity"]==("even","odd")[p])
            m,e=floor_record["dyadic"]
            d=arb((int(m),e))
            toll=(c**2/d).upper()
            schur=(h-toll).lower()
            # A positive shifted congruence on the scalar head and infinite
            # tail follows from Young with the already certified T >= d I.
            records.append({"parity":("even","odd")[p],"degree":p,
                            "spatial_replay_precision_bits":bits,
                            "physical_head":h_data, "spatial_cross":s_data,
                            "arch_cross":a_data, "pole_cross_norm_upper":upper(pole_cap),
                            "cross_norm_upper":upper(c),
                            "Schur_debit_upper":upper(toll),
                            "scalar_infinite_Schur_lower":lower(schur),
                            "pilot_strictly_positive":bool(schur>0)})
        return {"schema":"NUMERIA.V186S37.PHYSICAL_SCALAR_INFINITE_SCHUR.1",
                "N_per_parity":N,"width_exact":str(width),
                "compression_vetted":"span(e_p) plus the infinite Q1050 tail, for each parity p",
                "pilot_covers_finite_head_dimension_per_parity":1,
                "full_N1050_schur_certified":False,
                "records":records,
                "L2_certified":False,"L3_certified":False,"RH_certified":False}


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepared",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    cli=parser.parse_args()
    result=validate(cli.prepared)
    cli.out.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
