"""Certified high-order removal of the digamma remainder on cross blocks."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial
from flint import arb, acb
from NUMERIA_V186S31.certify import ball, envelope

N = 1050
CUT = 1000


@lru_cache(maxsize=None)
def bernoulli(n):
    if n == 0:
        return F(1)
    return -sum(comb(n+1,j)*bernoulli(j) for j in range(n))/(n+1)


def expansion(order):
    """Exact coefficients of t^-2j and bound for residual / t^-2(order+1)."""
    k = order
    if not 1 <= k <= 20:
        raise ValueError("Bernoulli order outside validated range")
    coeff = [F(0)]*(k+1)
    const = (F(1,2*(k+1))+2)/4**(k+1)
    for n in range(1,k+1):
        coeff[n] += F((-1)**(n-1),2*n*4**n)+F(2*(-1)**n,4**n)
        b = bernoulli(2*n)*F((-1)**(n+1)*4**n,2*n)
        for j in range(k-n+1):
            coeff[n+j] += b*F((-1)**j*comb(2*n+2*j-1,2*j),4**j)
        const += abs(b)*4**n
    const += 4**k*(F(32*factorial(2*k+1),6**(2*k+2))
                  + F(128*factorial(2*k+2),3*6**(2*k+3)))
    return tuple(coeff[1:]), const


def corrected_norm(width, parity, order):
    """Bound ||M_r K Q|| using V85 and the small-t Poisson envelope."""
    coeff, const = expansion(order)
    stop = arb(CUT)
    _, _, _, prefactor, rate = envelope(width,stop,parity,cut=N)
    mass = (prefactor*-(-rate*stop).expm1()).upper()
    a = ball(width)
    n = 2*N+parity
    df = factorial(2*n+1)//(2**n*factorial(n))
    c = 2*a*(2*n+1)/arb.pi()*(a**n/df)**2
    ratio = (2*n+5)*a**4/((2*n+1)*(2*n+3)**2*(2*n+5)**2)
    lo = (arb(1)/4).digamma()+arb(2).log()
    hi = acb(arb(1)/4,arb(1)/2).digamma().real+arb(2).log()
    if not (ratio < arb(1)/2 and lo.abs_upper() < 10 and hi.abs_upper() < 10
            and n >= 2*order):
        raise ArithmeticError("small-frequency hypotheses")
    small = ball(sum(map(abs,coeff))+11)
    low = 2*c*small**2/(2*n-4*order+1)
    high = ball(const)/stop**(2*order+2)
    return (low+mass*ball(const)**2+high**2).sqrt().upper()
