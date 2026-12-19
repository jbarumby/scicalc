"""Exact angular coefficients and the physical inverse-square compression."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import json
from math import comb, factorial as fac

from flint import acb, arb, ctx, fmpq


S37_WIDTH = F(
    "1567747107964574845403376415905098059221190157420217870999317688741496622992424149099200547/"
    "1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000"
)


def sign_pow(n):
    return -1 if n % 2 else 1


def radical(scale, radicand):
    """Return (sign, square) for scale * sqrt(radicand), exactly."""
    if scale == 0 or radicand == 0:
        return 0, F(0)
    return (1 if scale > 0 else -1), scale**2*radicand


def valid_triple(a,b,c):
    return min(a,b,c) >= 0 and abs(a-b) <= c <= a+b


def wigner_3j(a,b,c,x,y,z):
    """Racah formula for integer angular and magnetic indices."""
    if not valid_triple(a,b,c) or x+y+z != 0 or abs(x)>a or abs(y)>b or abs(z)>c:
        return 0, F(0)
    al,be,ga = a+b-c, a-x, b+y
    d,e = c-b+x, c-a-y
    summation = F(0)
    for k in range(max(0,-d,-e), min(al,be,ga)+1):
        denominator = fac(k)*fac(al-k)*fac(be-k)*fac(ga-k)*fac(d+k)*fac(e+k)
        summation += F(sign_pow(k), denominator)
    delta = F(fac(al)*fac(a-b+c)*fac(-a+b+c), fac(a+b+c+1))
    radicand = delta*fac(a+x)*fac(a-x)*fac(b+y)*fac(b-y)*fac(c+z)*fac(c-z)
    return radical(sign_pow(a-b-z)*summation, radicand)


def clebsch_gordan(a,b,c,x,y,z):
    phase, square = wigner_3j(a,b,c,x,y,-z)
    return sign_pow(a-b+z)*phase, square*(2*c+1)


def gaunt_legendre(a,b,c):
    """Integral of P_a P_b P_c on [-1,1]."""
    return 2*wigner_3j(a,b,c,0,0,0)[1]


def angular_ladder(ell,m,direction):
    if ell<0 or abs(m)>ell or direction not in (-1,1):
        raise ValueError("angular ladder indices")
    return F((ell-direction*m)*(ell+direction*m+1))


def coordinate_ladder(n,j):
    """Squared entry of multiplication by x/a in the normalized basis."""
    if n<0 or j<0:
        raise ValueError("negative polynomial degree")
    k=max(n,j)
    return F(k*k,(2*k-1)*(2*k+1)) if abs(n-j)==1 else F(0)


def commutator_casimir(m,j,n):
    """Entry (sign, square) of [Casimir, M_{P_j(x/a)}]."""
    coefficient = (m*(m+1)-n*(n+1))*gaunt_legendre(m,j,n)/2
    return radical(coefficient, (2*m+1)*(2*n+1))


@lru_cache(maxsize=None)
def coefficients(n):
    """Coefficients of P_n in increasing degree, for independent checks."""
    if n<0:
        raise ValueError("negative polynomial degree")
    result=[F(0)]*(n+1)
    for j in range(n//2+1):
        result[n-2*j]=F(sign_pow(j)*fac(2*n-2*j),2**n*fac(j)*fac(n-j)*fac(n-2*j))
    return result


def integrate(poly, a=F(-1), b=F(1)):
    return sum(coef*(b**(i+1)-a**(i+1))/(i+1) for i,coef in enumerate(poly))


def product(p,q):
    result=[F(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            result[i+j]+=x*y
    return result


def clamped_primitive_at_minus_one(poly):
    primitive=[F(0)]+[c/F(j+1) for j,c in enumerate(poly)]
    primitive[0]=-sum(sign_pow(j)*c for j,c in enumerate(primitive))
    return primitive


def inverse_square_correction(width,n0):
    """Square of the omitted n0→n0−2 double-primitive coefficient."""
    if width<=0 or n0<4:
        raise ValueError("positive width and degree n0 >= 4 required")
    return width**4/F((2*n0-1)**2*(2*n0-3)*(2*n0+1))


def checked_primitive_defect(n):
    """Direct rational polynomial integration at a=1, including normalization."""
    h=[-c for c in clamped_primitive_at_minus_one(
        clamped_primitive_at_minus_one(coefficients(n)))]
    if integrate(coefficients(n)) != 0 or integrate([F(0)]+coefficients(n)) != 0:
        raise ArithmeticError("non-clamped input")
    lost=integrate(product(h,coefficients(n-2)))
    projected=h[:]
    for j,c in enumerate(coefficients(n-2)):
        projected[j]-=lost*F(2*n-3,2)*c
    full=integrate(product(h,h))*F(2*n+1,2)
    compressed=integrate(product(projected,projected))*F(2*n+1,2)
    gap=full-compressed
    if gap != inverse_square_correction(F(1),n):
        raise ArithmeticError("incorrect compressed inverse-square defect")
    return gap


def gauss_check(a,b,c,bits=160):
    """Check exact Gaunt value with directed GL for the product polynomial."""
    order=(a+b+c+2)//2
    with ctx.workprec(bits):
        values=[]
        for j in range(max(1,order)):
            x,w=arb.legendre_p_root(max(1,order),j,weight=True)
            if not (w>0 and -1<x<1):
                raise ArithmeticError("uncertified Gauss node/weight")
            values.append(w*x.legendre_p(a)*x.legendre_p(b)*x.legendre_p(c))
        ball=sum(values,arb(0))
        q=gaunt_legendre(a,b,c)
        if not ball.contains(fmpq(q.numerator,q.denominator)):
            raise ArithmeticError("Gauss and rational Gaunt disagree")
    return {"degrees":[a,b,c],"order":max(1,order),"precision_bits":bits,
            "rational_value":str(q),"contains":True}


def endpoint(x):
    m,e=x.man_exp()
    return [str(m),int(e)]


def fourth_order_control():
    """Independent Binet calculation retaining the exact t^-4 term."""
    outer=F(512,3)*sum((F(comb(5,k)*fac(k),4**(5-k)*6**(k+1))*F(6-k,4)**(6-k)
                       for k in range(6)),F(0))
    C=F(32,63)+outer+F(1,384)+F(1,32)+F(5,48)+F(1,3)
    if C>=F(231,100):
        raise ArithmeticError("fourth-order bound")
    with ctx.workprec(192):
        cap=arb(fmpq(C.numerator,C.denominator))
        for t in (1,2,5,16,1000):
            x=arb(t)
            residual=(acb(arb(1)/4,x/2).digamma().real-(x/2).log()
                      +1/(24*x**2)+7/(960*x**4))
            if not residual.abs_upper()<cap/x**6:
                raise ArithmeticError("directed digamma sample violates bound")
    return {"coefficient_t_inverse_fourth_exact":"-7/960",
            "remainder_t_power":-6,"remainder_C_exact":str(C),
            "comparison_points":[1,2,5,16,1000],"precision_bits":192}


def evidence(width=S37_WIDTH):
    checks=0
    for a in range(7):
        for b in range(7):
            for c in range(7):
                expected=integrate(product(product(coefficients(a),coefficients(b)),coefficients(c)))
                if gaunt_legendre(a,b,c)!=expected:
                    raise ArithmeticError("Gaunt mismatch versus rational polynomial integration")
                checks+=1
    cg_checks=0
    for a in range(4):
        for b in range(4):
            for c in range(abs(a-b),a+b+1):
                for z in range(-c,c+1):
                    weight=sum((clebsch_gordan(a,b,c,x,z-x,z)[1]
                                for x in range(-a,a+1) if abs(z-x)<=b),F(0))
                    if weight!=1:
                        raise ArithmeticError("Clebsch–Gordan normalization mismatch")
                    cg_checks+=1
    ladder_checks=0
    for ell in range(9):
        for m in range(-ell,ell+1):
            if angular_ladder(ell,m,-1)-angular_ladder(ell,m,+1)!=2*m:
                raise ArithmeticError("angular ladder commutator mismatch")
            ladder_checks+=1
    defects=[]
    with ctx.workprec(256):
        for p in (0,1):
            n=2100+p
            q=inverse_square_correction(width,n)
            ball=arb(fmpq(q.numerator,q.denominator))
            if not ball>0:
                raise ArithmeticError("rank-one edge defect")
            defects.append({"parity":("even","odd")[p],"first_tail_degree":n,
                            "exact":str(q),"lower_dyadic":endpoint(ball.lower()),
                            "upper_dyadic":endpoint(ball.upper())})
    shift = {str(n):str(integrate(coefficients(n),F(-1,2),F(1,2)))
             for n in (2,4,6,8)}
    sample=[{"degrees":list(j),"magnetic":list(m),
             "3j_sign_and_square_exact":[phase,str(square)]}
            for j,m in [((1,1,0),(1,-1,0)),((1,1,1),(1,0,-1)),((2,2,2),(0,0,0)),
                        ((2,3,4),(0,0,0)),((2,3,4),(1,-2,1))]
            for phase,square in [wigner_3j(*j,*m)]]
    phase,square=commutator_casimir(3,1,2)
    return {"schema":"NUMERIA.V186S41.EXACT_ANGULAR_COEFFICIENTS.1",
            "width_exact":str(width),"N_per_parity":1050,
            "gaunt_rational_polynomial_checks":checks,"CG_rational_norm_checks":cg_checks,
            "angular_ladder_commutator_checks":ladder_checks,
            "gauss_checks":[gauss_check(*j) for j in [(2,2,2),(2,3,4),(2,4,6),(6,7,9),(0,6,6)]],
            "wigner_samples":sample,
            "Casimir_coordinate_commutator_row3_column2_sign_and_square":[phase,str(square)],
            "translation_counterexample":{"half_interval":1,"shift_exact":"1/2",
                    "unnormalized_step_crosses_even_degrees":shift},
            "generic_isometry_counterexample":{"KM2K":"5/2","KMK_squared":"9/4","defect":"1/4"},
            "direct_polynomial_cutoff_defects":[str(checked_primitive_defect(i)) for i in range(4,10)],
            "Q1050_compressed_square_defects":defects,"defect_rank_per_parity":1,
            "independent_fourth_order_Binet_control":fourth_order_control(),
            "prime_shift_rotational_selection_adopted":False,
            "L2_certified":False,"L3_certified":False,"RH_certified":False}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--width",type=F,default=S37_WIDTH)
    args=parser.parse_args()
    print(json.dumps(evidence(args.width),indent=2,sort_keys=True))
