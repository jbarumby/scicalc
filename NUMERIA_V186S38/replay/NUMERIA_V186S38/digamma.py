"""Directed Bernoulli removal in the physical Legendre tail at N=1050."""
from fractions import Fraction
from math import factorial

from flint import acb, arb

from NUMERIA_V186S31.certify import ball, envelope


N = 1050
# Binet split at u=t/4 and elementary rational remainders.
BINET_REMAINDER = Fraction(4, 15) + Fraction(128, 3) * (
    Fraction(1, 384) + Fraction(27, 64 * 192) + Fraction(1, 4 * 144)
    + Fraction(1, 4 * 216)
)
T4_COEFFICIENT = (BINET_REMAINDER + Fraction(1, 64)
                  + Fraction(1, 8) + Fraction(1, 4))


def inverse_square_legendre(width, m, n):
    """Exact directed entry of K* t^(-2) K, with one degree at least two."""
    if n < 2:
        m, n = n, m
    if m < 0 or n < 2:
        raise ValueError("need nonnegative degrees with at least one degree >= 2")
    a = ball(width)
    if m == n:
        return a*a/(2*n+1)*(1/arb(2*n+3)+1/arb(2*n-1))
    if m == n+2:
        return -a*a/((arb((2*m+1)*(2*n+1))).sqrt()*(2*n+3))
    if m == n-2:
        return -a*a/((arb((2*m+1)*(2*n+1))).sqrt()*(2*n-1))
    return arb(0)


def leading_arch_correction(width, m, n):
    """Exact t^(-2) term of Re psi(1/4+i t/2)-log(t/2)."""
    return -inverse_square_legendre(width,m,n)/24


def corrected_arch_tail(width, parity):
    """Directed upper norm of [alpha-log(t/(2*pi))+1/(24*t^2)] K Q."""
    if parity not in (0,1) or T4_COEFFICIENT >= 1:
        raise ArithmeticError("digamma constants or parity")
    a = ball(width)
    n = 2*N+parity
    stop = arb(1000)
    _,_,_,prefactor,rate = envelope(width,stop,parity,cut=N)
    mass = (prefactor * -(-rate*stop).expm1()).upper()
    df = factorial(2*n+1)//(2**n*factorial(n))
    c = 2*a*(2*n+1)/arb.pi()*(a**n/df)**2
    ratio = (2*n+5)*a**4/((2*n+1)*(2*n+3)**2*(2*n+5)**2)
    if not ratio < arb(1)/2:
        raise ArithmeticError("Poisson trace ratio on [0,1]")
    initial_log = (arb(1)/4).digamma() + arb(2).log()
    final_log = acb(arb(1)/4,arb(1)/2).digamma().real + arb(2).log()
    if not (initial_log.abs_upper() < 10 and final_log.abs_upper() < 10):
        raise ArithmeticError("small-frequency digamma range")
    # |alpha-log(t/(2*pi))+1/(24*t^2)| <= 12/t^2 on (0,1].
    low = 288*c/(2*n-3)
    high = ball(T4_COEFFICIENT)**2/stop**8
    return (low+mass+high).sqrt().upper()
