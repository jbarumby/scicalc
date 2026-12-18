"""Directed scalar Schur pilots in P_1050 and its physical infinite complement."""

import argparse
from fractions import Fraction as F
import json
from math import factorial
from pathlib import Path

from flint import acb, arb, ctx

from NUMERIA_V186S31.certify import PRIME_TERMS, ball, envelope, lower, upper
from NUMERIA_V186S32.spatial_tail import arch_binet

TAIL_LO = {"even": F("0.65752"), "odd": F("0.65799")}
CUT = 1050
BOOST_STOP = 1300
BOOST = 2**26
ARCH_THRESHOLD = 1338


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def poly_value(coeff, x):
    value = arb(0)
    for c in coeff[::-1]:
        value = value*x+c
    return value


def derivatives(coeff):
    seq = [coeff]
    while len(seq[-1]) > 1:
        seq.append([i*c for i, c in enumerate(seq[-1]) if i])
    return seq


def norm_variation(derive, left, right, critical_points):
    """Total variation including jumps to zero, with exactly isolated extrema."""
    inside = [x for x in critical_points if x>left and x<right]
    require(all(x in inside or x<left or x>right for x in critical_points),
            "ambiguous variation endpoint")
    values = [poly_value(derive[0], x) for x in [left,*inside,right]]
    return abs(values[0])+sum((abs(x-y) for x, y in zip(values, values[1:])),arb(0))+abs(values[-1])


def concentration_data(width, p):
    with ctx.workprec(384):
        _, _, _, mass, rate = envelope(width, arb(BOOST_STOP), p)
        concentration = (mass * -(-rate*BOOST_STOP).expm1()).upper()
    require(concentration > 0, "valid Bessel concentration")
    return concentration


def upper_arch(t):
    return (t/(2*arb.pi())).log()+1/(8*t**2)+1/(3*t)


def endpoint_transform(parity, t, inv, x, polynomial_jet):
    """One boundary of an integration-by-parts formula with the +itx phase."""
    sn, cs = (t*x).sin_cos()
    trig = (cs, sn, -cs, -sn) if parity==0 else (sn, -cs, -sn, cs)
    result = arb(0)
    for m in range(len(polynomial_jet)-1,-1,-1):
        result = (result+(-1)**m*polynomial_jet[m]*trig[(m+1)%4])*inv
    return result


def interval_transform(parity, t, inv, endpoint_data):
    return sum((endpoint_transform(parity,t,inv,x,jet) for x,jet in endpoint_data),arb(0))


def polynomial_integral(coeff, left, right):
    return sum((c*(right**(k+1)-left**(k+1))/(k+1) for k,c in enumerate(coeff)),arb(0))


def product(p, q):
    out = [arb(0) for _ in range(len(p)+len(q)-1)]
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            out[i+j] += x*y
    return out


def combine_shifts(derive, x, shift):
    return [poly_value(poly,x-shift) for poly in derive]


def shift_polynomial(derive, s):
    return [poly_value(poly,-s)/factorial(i) for i,poly in enumerate(derive)]


def exp_polynomial_overlap(derive, a):
    # Primitive of e^(x/2) times a polynomial.
    return sum(((-1)**i*2**(i+1)*((a/2).exp()*poly_value(p,a)-
                (-a/2).exp()*poly_value(p,-a)) for i,p in enumerate(derive)),arb(0))


def variant(a, p):
    if p==0:
        normalization=(arb(5)/(2*a)).sqrt()
        coeff=[-normalization/2,arb(0),normalization*3/(2*a*a)]
        crit=[arb(0)]
    else:
        normalization=(arb(7)/(2*a)).sqrt()
        coeff=[arb(0),-normalization*3/(2*a),arb(0),normalization*5/(2*a**3)]
        crit=[-a/arb(5).sqrt(),a/arb(5).sqrt()]
    return derivatives(coeff), crit


def pole_response(t, a, p):
    sb, cb = (a/2).sinh(),(a/2).cosh()
    sn, cs = (a*t).sin_cos()
    numerator = sb*cs/2+t*cb*sn if p==0 else cb*sn/2-t*sb*cs
    return 2*numerator/((arb(1)/4+t*t)*arb.pi().sqrt())


def variation_tail(start, variation_f, variation_y, base):
    """Bound R=(alpha-log(start/(2pi)))Kf-KY on t>=start."""
    t = arb(start)
    eps = 2/t**2+1/(3*t)
    vf = variation_f
    vy = variation_y+vf*eps
    # Moments of log(t/start)^k against dt/t^2 are k!/start.
    return ((vy**2+2*vy*vf+2*vf**2)/(arb.pi()*t*base)).upper()


def audit_direction(width, p, cutoff, mesh, h_mesh):
    p_name = ("even","odd")[p]
    a = ball(width)
    norm = 2/arb.pi().sqrt()
    f, crit = variant(a, p)
    f_coeff=f[0]
    ff = polynomial_integral(product(f_coeff,f_coeff),-a,a)
    require(ff.contains(1), "Legendre physical normalization")
    # Build the positive arithmetic operator A by exact shifts. Factor two
    # for a symmetric pair follows from parity before taking the transform.
    e_data = [(a,combine_shifts(f,a,arb(0))), (arb(0),[-v for v in combine_shifts(f,arb(0),arb(0))])]
    a_data = [(a,[arb(0) for _ in f])]
    arithmetic=arb(0)
    var_f = norm_variation(f,-a,a,crit)
    var_a = arb(0)
    for q,prime in PRIME_TERMS+((23,23),):
        s = arb(q).log()
        c = arb(prime).log()/arb(q).sqrt()
        require(0<s<2*a, "shift support")
        a_data[0][1][:] = [u+c*v for u,v in zip(a_data[0][1], combine_shifts(f,a,s),strict=True)]
        a_data.append((s-a,[-c*x for x in combine_shifts(f,s-a,s)]))
        arithmetic += 2*c*polynomial_integral(product(f_coeff, shift_polynomial(f,s)),s-a,a)
        var_a += 2*c*norm_variation(f,-a,a-s,crit)
    v_inner=exp_polynomial_overlap(f,a)
    pole_signed_coefficient = (-1)**p*2*v_inner
    pole = pole_signed_coefficient*v_inner
    va_pole=4*(a/2).cosh()-2 if p==0 else 4*(a/2).sinh()
    vy = var_a+abs(pole_signed_coefficient)*va_pole

    # Independent physical diagonal via a lower integral. All omitted
    # frequencies above h_stop have nonnegative archimedean multiplier.
    h_stop=64
    require(arch_binet(h_stop)>0, "arch tail nonnegative")
    taylor = [polynomial_integral([arb(0)]*j+f_coeff,0,a)*(-1)**((j-p)//2)/factorial(j)
              if j%2==p else arb(0) for j in range(40)]
    fremainder = (norm*a*(a**40)/factorial(40)*
                  sum(abs(c)*a**i for i,c in enumerate(f_coeff))).upper()
    spec_h=arb(0)
    lhs=((arb(1)/4).digamma()-arb.pi().log()).lower()
    cell_counter=0
    for j in range(h_stop*h_mesh):
        t=arb(2*j+1)/(2*h_mesh)+arb(0,arb(1)/(2*h_mesh))
        beta=arb(j+1)/h_mesh
        rhs=(acb(arb(1)/4,beta/2).digamma().real-arb.pi().log())
        alpha=lhs.union(rhs.upper())
        k = norm*poly_value(taylor,t)+arb(0,fremainder) if j<h_mesh else norm*interval_transform(p,t,1/t,e_data)
        spec_h += (alpha*k**2).lower()/h_mesh
        lhs=rhs.lower()
        cell_counter+=1
    h_lower=(spec_h-arithmetic+pole).lower()

    # Replace a small amount of the isotropic tail floor by a large
    # low-frequency weight using ||1_[0,s] KQ||^2 <= concentration.
    concentration=concentration_data(width,p)
    d = ball(TAIL_LO[p_name])
    d_boosted=(d-BOOST*concentration).lower()
    require(d_boosted>0, "boost must preserve tail coercivity")
    require(cutoff>ARCH_THRESHOLD and cutoff>BOOST_STOP and mesh>0, "mid integration cover")
    center=(arb(cutoff)/(2*arb.pi())).log()
    arch_low=((arb(1)/4).digamma()-arb.pi().log()).lower()
    low_arch_abs = max(abs(arch_low-center).upper(),abs(upper_arch(arb(BOOST_STOP))-center).upper())
    # ||cosh(x/2)||² = sinh(a)+a; ||sinh(x/2)||² = sinh(a)-a.
    vp_norm=(a.sinh()+(-1)**p*a).sqrt()
    low_r_norm=(low_arch_abs+ball(F("4.702518"))+abs(pole_signed_coefficient)*vp_norm).upper()
    low_debit=(low_r_norm**2/(d_boosted+BOOST)).upper()

    def weight(t):
        increase=max(arb(0),(arch_binet(t)-arch_binet(ARCH_THRESHOLD)).lower()) if t>=ARCH_THRESHOLD else arb(0)
        return (d_boosted+increase).lower()

    # Preserve the signed oscillatory cross response in each interval.
    upper_integral=arb(0)
    upper_without_boost=arb(0)
    mid_cells = 0
    for j in range(BOOST_STOP*mesh,cutoff*mesh):
        t=arb(2*j+1)/(2*mesh)+arb(0,arb(1)/(2*mesh))
        right=arb(j+1)/mesh
        alpha=arch_binet(F(j,mesh)).lower().union(upper_arch(right).upper())
        inv=1/t
        response=((alpha-center)*norm*interval_transform(p,t,inv,e_data)-
                  norm*interval_transform(p,t,inv,a_data)+
                  pole_signed_coefficient*pole_response(t,a,p))
        val=(response**2).upper()
        upper_integral += val/(weight(F(j,mesh))*mesh)
        upper_without_boost += val/(d*mesh)
        mid_cells+=1
    high_debit=variation_tail(cutoff,var_f,vy,weight(cutoff))
    high_without_weight=variation_tail(cutoff,var_f,vy,d)
    coupling=(low_debit+upper_integral+high_debit).upper()
    schur=(h_lower-coupling).lower()
    return {
        "parity":p_name,"degree":2+p,"head_modes_per_parity":CUT,
        "fixed_tail_floor":str(TAIL_LO[p_name]),
        "Q1050_concentration_at_1300_upper":upper(concentration),
        "spectral_low_boost":BOOST,"remaining_floor_lower":lower(d_boosted),
        "head_frequency_cells":cell_counter,"head_frequency_stop":h_stop,
        "center_arch_multiplier_upper":upper(center),"cross_frequency_cells":mid_cells,"cross_frequency_stop":cutoff,
        "physical_head_direction_lower":lower(h_lower),
        "alpha_head_part_lower":lower(spec_h),"arithmetic_shift_form_upper":upper(arithmetic),
        "pole_form_lower":lower(pole),
        "weighted_cross_low_upper":upper(low_debit),
        "weighted_cross_mid_upper":upper(upper_integral),
        "weighted_cross_high_upper":upper(high_debit),
        "unweighted_bound_same_mid_high_upper":upper(upper_without_boost+high_without_weight),
        "coupling_upper":upper(coupling),
        "schur_direction_lower":lower(schur),"schur_direction_positive":bool(schur>0),
    }


def authenticate(bundle):
    from NUMERIA_V186S31.certify import inputs
    from hashlib import sha256
    fixture=bundle/"AUDIT_REPLAY_FULL/results/HYBRID.json"
    raw=fixture.read_bytes()
    require(sha256(raw).hexdigest()=="1b65691a8fef56aa2546206007d5065971dc2bf14f1d7af8bfca1e1c3c3639a0",
            "S32 hybrid fixture digest")
    data=json.loads(raw)
    c=F(data["spatial_schur"]["common_threshold_cap_exact"])
    require(c < F("4.702518") and data["cut_per_parity"]==CUT, "hybrid cap and cut")
    with ctx.workprec(384):
        width,_=inputs(bundle/"NUMERIA_V186S32/sources/v97-prepared.zip")
    require(F(data["width_exact"])==width, "hybrid width")
    for row in data["positive_compression_candidates"]:
        if row["r"]==ARCH_THRESHOLD:
            m,e=row["compression_floor_lower"]["dyadic"]
            require(F(int(m))*F(2)**e>TAIL_LO[row["parity"]],"rounded tail floor")
    return width


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bundle",type=Path,required=True,help="extracted S32 replay-full directory")
    p.add_argument("--bits",type=int,default=320)
    p.add_argument("--cutoff",type=int,default=8192)
    p.add_argument("--mesh",type=int,default=4)
    p.add_argument("--h-mesh",type=int,default=256)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--only",type=int,choices=[0,1])
    args=p.parse_args()
    width=authenticate(args.bundle)
    with ctx.workprec(args.bits):
        dirs=[audit_direction(width,k,args.cutoff,args.mesh,args.h_mesh)
              for k in ([args.only] if args.only is not None else [0,1])]
    out={"schema":"NUMERIA.S37.WEIGHTED_PHYSICAL_DIRECTION_SCHUR.1","bits":args.bits,
         "width_exact":str(width),"N":CUT,"directories":[*dirs],
         "scope":"scalar directions paired with the actual full infinite Q_N at the same physical width",
         "whole_head_schur_certified":False,"L2_certified":False,"L3_certified":False,"RH_certified":False}
    args.out.write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
