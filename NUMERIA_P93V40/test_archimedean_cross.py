"""Independent rational moments for the logarithmic part of the cross block."""

from fractions import Fraction
from math import comb
import unittest

from flint import arb, ctx

from .archimedean_cross import endpoint_log_cross, endpoint_log_tail_bound


def _shifted_coefficients(degree):
    return [(-1)**(degree+k)*comb(degree, k)*comb(degree+k, k)
            for k in range(degree+1)]


def _logarithmic_moment(m, n):
    polys = _shifted_coefficients(m), _shifted_coefficients(n)
    harmonic = [Fraction(0)]
    for k in range(1, m+n+2):
        harmonic.append(harmonic[-1] + Fraction(1, k))
    integral = Fraction(0)
    constant = Fraction(0)
    for i, x in enumerate(polys[0]):
        for j, y in enumerate(polys[1]):
            exponent = i+j+1
            constant += Fraction(x*y, exponent)
            integral -= x*y*(Fraction(1, exponent**2)+harmonic[exponent]/exponent)
    if constant:
        raise ArithmeticError("orthogonality did not eliminate log(4)")
    return 2*integral


class ArchimedeanCrossTests(unittest.TestCase):
    def test_two_parities_against_exact_logarithmic_moments(self):
        with ctx.workprec(256):
            for parity in (0, 1):
                block = endpoint_log_cross(4, 9, parity)
                for j in range(4):
                    for i in range(4, 9):
                        m, n = 2*i+parity, 2*j+parity
                        integral = _logarithmic_moment(m, n)
                        exact = -arb(integral.numerator)/integral.denominator
                        exact *= arb((2*m+1)*(2*n+1)).sqrt()/4
                        self.assertTrue(block[i-4, j].overlaps(exact))
                        self.assertEqual(integral, Fraction(-4, m*(m+1)-n*(n+1)))

    def test_geometric_tail_bound_encloses_direct_finite_norm(self):
        with ctx.workprec(256):
            vector = [arb(2), -arb(3)/2, arb(1)/5]
            for parity in (0, 1):
                block = endpoint_log_cross(3, 40, parity)
                samples = [sum((block[i, j]*vector[j] for j in range(3)), arb(0))
                           for i in range(8, block.nrows())]
                direct = sum((abs(sample).upper()**2 for sample in samples), arb(0)).sqrt()
                self.assertTrue(direct < endpoint_log_tail_bound(vector, 11, parity))


if __name__ == "__main__":
    unittest.main()
