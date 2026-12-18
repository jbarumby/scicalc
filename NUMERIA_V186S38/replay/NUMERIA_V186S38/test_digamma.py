"""Checks independent of the Schur and Galerkin code."""
from fractions import Fraction as F
import unittest

from flint import acb, arb, arb_poly, ctx

from NUMERIA_V186S37.physical_probes import coefficients

try:
    from .digamma import inverse_square_legendre, T4_COEFFICIENT
except ImportError:
    from digamma import inverse_square_legendre, T4_COEFFICIENT


class Digamma(unittest.TestCase):
    def test_double_primitive_checked_by_polynomial_integration(self):
        width=F(3,2)
        with ctx.workprec(256):
            a=arb(3)/2
            for n in range(2,9):
                pn=arb_poly(list(coefficients(n)))*arb((1,-n))
                prim=pn.integral()
                prim=prim-prim(-1)
                second=prim.integral()
                second=second-second(-1)
                for m in range(11):
                    pm=arb_poly(list(coefficients(m)))*arb((1,-m))
                    integral=(pm*second).integral()
                    value=-a*a*arb((2*m+1)*(2*n+1)).sqrt()/2*(integral(1)-integral(-1))
                    self.assertTrue(value.overlaps(inverse_square_legendre(width,m,n)))
                    if abs(m-n)>2 or (m-n)%2:
                        self.assertEqual(inverse_square_legendre(width,m,n),arb(0))

    def test_directed_digamma_evaluations(self):
        self.assertEqual(T4_COEFFICIENT,F(25547,25920))
        with ctx.workprec(192):
            for n in (1,2,5,16,1000):
                t=arb(n)
                psi=acb(arb(1)/4,t/2).digamma().real
                rem=psi-(t/2).log()+1/(24*t*t)
                self.assertLess(rem.abs_upper(),arb(1)/t**4)
