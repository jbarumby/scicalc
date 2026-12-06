import unittest
from fractions import Fraction as F
from math import comb,factorial
from .operator_budget import gauss_average_factor,operator_error,legacy_entry

class Tests(unittest.TestCase):
    def test_monic_shifted_legendre_norm(self):
        # Norm of monic shifted P_n on [0,1], computed independently
        # from its explicit rational coefficients.
        for n in (1,2,3,4,8,12,24):
            c=[F((-1)**(n-k)*comb(n,k)*comb(n+k,k),comb(2*n,n)) for k in range(n+1)]
            self.assertEqual(c[-1],1)
            square_integral=sum((x*y/F(i+j+1) for i,x in enumerate(c) for j,y in enumerate(c)),F(0))
            self.assertEqual(square_integral/factorial(2*n),gauss_average_factor(n))
    def test_gl1_quadratic(self):
        self.assertEqual(2*gauss_average_factor(1),F(1,3)-F(1,4))
    def test_reduction(self):
        a=F(1568,1000);p=F(157,50);m=F(73845799753,16000000)
        for n in (8,12,16,20,24,28,32):
            self.assertLess(operator_error(a,p,m,n),legacy_entry(a,p,m,n))
        self.assertLess(operator_error(a,p,m,24),F(1,10**120))
    def test_bad_order(self):
        for n in (0,-1,True):
            with self.assertRaises(ValueError):gauss_average_factor(n)
    def test_bad_geometry(self):
        with self.assertRaises(ValueError):operator_error(1,3,-1,8)
if __name__=='__main__':unittest.main()
