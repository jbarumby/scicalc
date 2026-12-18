"""Interval probes of the same physical Weil H, C and T at N=1050."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import json
from math import comb, factorial
from pathlib import Path

from flint import acb, arb, arb_poly, ctx, fmpq

from NUMERIA_V186S31.certify import PRIME_TERMS, ball, envelope, inputs, lower, upper

N = 1050
HEAD_MODES = {0: (0, 2, 4), 1: (1, 3, 5)}
TAIL_MODES = {p: (2*N+p, 2*N+p+2) for p in (0, 1)}
ACTIVE_TERMS = PRIME_TERMS + ((23, 23),)


@lru_cache(maxsize=None)
def coefficients(n):
    """Integer coefficients of 2**n P_n."""
    coeffs = [0]*(n+1)
    for j in range(n//2+1):
        coeffs[n-2*j] = (-1)**j * comb(n, j)*comb(2*n-2*j, n)
    return tuple(coeffs)


@lru_cache(maxsize=None)
def factorials(n):
    values = [1]
    for k in range(1, n+1):
        values.append(values[-1]*k)
    return tuple(values)


@lru_cache(maxsize=None)
def correlation_polynomial(m, n):
    """Unnormalized exact integral P_m(v-y)P_n(v) from v=y-1 to 1."""
    result = [F(0)]*(m+n+2)
    for j, u in enumerate(coefficients(m)):
        if not u:
            continue
        for k, v in enumerate(coefficients(n)):
            if not v:
                continue
            for ell in range(j+1):
                power = k+ell+1
                c = F(u*v*comb(j, ell)*(-1)**(j-ell), 2**(m+n)*power)
                result[j-ell] += c
                for q in range(power+1):
                    result[j-ell+q] -= c*comb(power, q)*(-1)**(power-q)
    return tuple(result)


def normalization(m, n):
    return arb((2*m+1)*(2*n+1)).sqrt()/2


def polynomial(values, x):
    value = x*0
    for c in reversed(values):
        value = x*value+c
    return value


def arch_low_pair(width, m, n):
    """Apply an exact digamma translation representation to two low modes."""
    a = ball(width)
    delta = int(m == n)
    terms = correlation_polynomial(m, n)
    origin = F(2, 2*m+1) if m == n else F(0)
    if terms[0] != origin:
        raise ArithmeticError("Legendre normalization")
    normalized = [ball(-c)*normalization(m,n) for c in terms[1:]]

    def integrand(y, _analytic):
        z = a*y
        return polynomial(normalized,y)*(z/2).exp()/(acb(0,1)*z).sinc()

    integral = acb.integral(integrand, 0, 2, rel_tol=arb((1,-128)), abs_tol=arb((1,-128)))
    edge = (-a).exp()
    alpha0 = (arb(1)/4).digamma()-arb.pi().log()
    return integral.real+delta*(alpha0+edge.atanh()*2+edge.atan()*2)


def arch_log_pair(width, m, n):
    """Mellin derivative of the normalized Fourier-Legendre Gram."""
    if (m-n)%2:
        return arb(0)
    if m == n:
        return (arb(fmpq(2*m+1,2)).digamma()+arb(fmpq(2*m+3,2)).digamma())/2-(arb.pi()*ball(width)).log()
    return 2*normalization(m,n)/ (abs(n-m)*(m+n+1))


def arch_tail_residual(width, parity):
    """Directed upper norm for (alpha-log(t/(2*pi))) K Q_N."""
    a = ball(width)
    end=arb(1000)
    _,_,_,prefactor,decay = envelope(width,end,parity)
    mass = (-(-decay*end).expm1()*prefactor).upper()
    n=2*N+parity
    # Integral representation gives |j_n(a t)| <= (a t)^n/(2n+1)!!.
    # Sum the 1-band squared traces with scalar ratio <=1/2 on the parity steps.
    doublefactorial = factorial(2*n+1)//(2**n*factorial(n))
    c = 2*a*(2*n+1)/arb.pi() * (a**n/doublefactorial)**2
    # At t≤1, |alpha(t)-log(t/(2 pi))| ≤ 10+|log t|.
    very_low = 2*c*( 100/arb(2*n+1)+20/arb(2*n+1)**2+2/arb(2*n+1)**3 )
    if not ((2*n+5)*a**4/((2*n+1)*(2*n+3)**2*(2*n+5)**2)) < arb(1)/2:
        raise ArithmeticError("low-band ratio")
    if not (((arb(1)/4).digamma()+arb(2).log()).abs_upper() < 10
            and (arch_alpha(arb(1))+ (2*arb.pi()).log()).abs_upper() < 10):
        raise ArithmeticError("low-band digamma range")
    return (very_low+4*mass+4/end**4).sqrt().upper()


def arch_alpha(t):
    return acb(arb(1)/4,t/2).digamma().real-arb.pi().log()


def low_high_prime_shift(a, m, n, displacement):
    """Evaluate a low-high correlation using primitives of Legendre P_n."""
    y = displacement/a
    x = y-1
    # Expand P_m(v-y) in powers, then replace each v^j P_n(v)
    # by the sparse recurrence v P_k(v) in the Legendre basis.
    basis={n:arb(1)}
    prime={}
    low_coeff=coefficients(m)
    for k in range(m+1):
        c = sum((arb(fmpq(low_coeff[j]*comb(j,k),2**m))*(-y)**(j-k)
                 for j in range(k,m+1)),arb(0))
        for degree, value in basis.items():
            prime[degree] = prime.get(degree,arb(0))+c*value
        if k == m:
            break
        shifted={}
        for degree,value in basis.items():
            shifted[degree+1] = shifted.get(degree+1,arb(0))+value*(degree+1)/(2*degree+1)
            if degree:
                shifted[degree-1] = shifted.get(degree-1,arb(0))+value*degree/(2*degree+1)
        basis=shifted
    polynomials={}
    def legendre(k):
        if k not in polynomials:
            polynomials[k]=x.legendre_p(k)
        return polynomials[k]
    result=sum((v*(1-x if deg==0 else (legendre(deg-1)-legendre(deg+1))/(2*deg+1))
                for deg,v in prime.items()),arb(0))
    return normalization(m,n)*result


def shifted_legendre(n, halfwidth, midpoint):
    """Taylor-shift P_n(midpoint+halfwidth*x) by a factorial convolution."""
    coeffs, fac = coefficients(n), factorials(n)
    rev = arb_poly([arb(coeffs[k])*fac[k] for k in range(n,-1,-1)])
    cur=arb(1)
    powers=[cur]
    for k in range(1,n+1):
        cur=cur*midpoint/k
        powers.append(cur)
    s=rev*arb_poly(powers)
    cur=arb((1,-n))
    out=[]
    for k in range(n+1):
        out.append(cur*s[n-k])
        cur=cur*halfwidth/(k+1)
    return out


def interval_relative_accuracy(x, threshold):
    return x.is_finite() and x.rad()<arb((1,-threshold))


def prime_shift_block(width, modes, displacement_of, *, minimum_accuracy=65):
    """Build same-parity high–high shift entries by precision refinement."""
    for precision in (512,1024,2048,4096,8192):
        with ctx.workprec(precision):
            a=ball(width)
            midpoint=displacement_of()/ (2*a)
            halfwidth=1-midpoint
            values={n:shifted_legendre(n,halfwidth,midpoint) for n in modes}
            block={}
            for i,m in enumerate(modes):
                left=arb_poly([(-1)**k*c for k,c in enumerate(values[m])])
                for n in modes[i:]:
                    prod=left*arb_poly(values[n])
                    integral=2*sum((prod[k]/(k+1) for k in range(0,m+n+1,2)),arb(0))
                    block[m,n]=(-1)**m*normalization(m,n)*halfwidth*integral
            if all(interval_relative_accuracy(value,minimum_accuracy) for value in block.values()):
                return block,precision
    raise ArithmeticError("high-high shift insufficient ball accuracy")


def poles_vector(a, n):
    """Physical exp(x/2) projection in a normalized Legendre direction."""
    z=a/2
    df=factorial(2*n+1)//(2**n*factorial(n))
    spherical=(z**n/df)*(z**2/4).hypgeom_0f1(arb(fmpq(2*n+3,2)))
    return (2*a*(2*n+1)).sqrt()*spherical


def interval_pair(z):
    if not z.is_finite():
        raise ArithmeticError("nonfinite directed result")
    return {"lower":lower(z),"upper":upper(z)}


def certify(prepared):
    with ctx.workprec(384):
        width,_=inputs(prepared)
        a=ball(width)
        results={}
        for p in (0,1):
            h_modes,t_modes=HEAD_MODES[p],TAIL_MODES[p]
            residual=arch_tail_residual(width,p)
            vectors={n:poles_vector(a,n) for n in h_modes+t_modes}
            terms={}
            precisions={}
            for q,prime in ACTIVE_TERMS:
                shift=arb(q).log()
                high,used=prime_shift_block(width,t_modes,lambda:arb(q).log())
                precisions[str(q)]=used
                c=arb(prime).log()/arb(q).sqrt()
                shifts={}
                for modes in (h_modes,t_modes):
                    for i,m in enumerate(modes):
                        for n in modes[i:]:
                            shifts[m,n]=high[m,n] if m in t_modes else \
                                normalization(m,n)*polynomial([ball(z) for z in correlation_polynomial(m,n)],shift/a)
                for m in h_modes:
                    for n in t_modes:
                        shifts[m,n]=low_high_prime_shift(a,m,n,shift)
                terms[q]={pair:-2*c*z for pair,z in shifts.items()}
            def build(pairs):
                rows=[]
                for m,n in pairs:
                    arch=arch_low_pair(width,m,n) if n in h_modes else arch_log_pair(width,m,n)+arb(0,residual)
                    shifts={q:v[m,n] for q,v in terms.items()}
                    pole=2*(-1)**p*vectors[m]*vectors[n]
                    whole=arch+sum(shifts.values(),arb(0))+pole
                    rows.append({"m":m,"n":n,"archimedean":interval_pair(arch),
                                 "signed_prime_shift_total":interval_pair(sum(shifts.values(),arb(0))),
                                 "signed_pole":interval_pair(pole),"physical_Weil":interval_pair(whole)})
                return rows
            results[str(p)]={
                "H_probes":build((m,n) for i,m in enumerate(h_modes) for n in h_modes[i:]),
                "C_probes":build((m,n) for m in h_modes for n in t_modes),
                "T_probes":build((m,n) for i,m in enumerate(t_modes) for n in t_modes[i:]),
                "arch_remainder_KQ_upper":upper(residual),
                "adaptive_high_high_precisions":precisions,
            }
        return {"schema":"NUMERIA.V186S37.PHYSICAL_PROBES.1","cut_per_parity":N,
                "width_exact":str(width),"active_prime_powers":[q for q,_ in ACTIVE_TERMS],
                "parities":results,"S30_historical_binding_certified":False,
                "full_head_tail_schur_certified":False,
                "L2_certified":False,"L3_certified":False,"RH_certified":False}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepared",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    args.out.write_text(json.dumps(certify(args.prepared),indent=2,sort_keys=True)+"\n")
