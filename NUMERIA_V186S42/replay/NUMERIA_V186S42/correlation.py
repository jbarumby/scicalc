"""Exact contact correlation using integer convolution and beta integrals."""
from fractions import Fraction
from functools import lru_cache
from math import comb, factorial
from flint import fmpq, fmpq_poly, fmpz_poly


@lru_cache(maxsize=None)
def weighted_taylor(n):
    """Coefficients 2^i i! [z^i] P_n(1-z), stored as integers."""
    if n < 0:
        raise ValueError("Legendre degree must be nonnegative")
    rise=1
    coeff=[]
    for i in range(n+1):
        if i:
            rise*=n+i
        coeff.append((-1)**i*comb(n,i)*rise)
    return fmpz_poly(coeff)


@lru_cache(maxsize=None)
def correlation(m,n):
    """Coefficients in y of the integral P_m(x-y) P_n(x), y-1 <= x <= 1."""
    # d=2-y and s=x-y+1. The beta integral of s^i(d-s)^j is
    # i!j! d^(i+j+1)/(i+j+1)!. Even for odd m,n this retains the sign.
    poly=weighted_taylor(m)*weighted_taylor(n)
    terms=[fmpq(0)]+[fmpq((-1)**m*a,2**i*factorial(i+1)) for i,a in enumerate(poly)]
    out=fmpq_poly(terms)(fmpq_poly([2,-1]))
    return tuple(Fraction(int(out[i].p),int(out[i].q)) for i in range(m+n+2))
