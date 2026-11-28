"""Checks for the spatial kernel identities used by the exact Weil form."""

from fractions import Fraction
import unittest

from flint import acb, arb, ctx


def _singular_action(coefficients):
    """Apply ∫_{-1}^1 (p(x)-p(y))/|x-y| dy in the monomial basis."""
    result = [Fraction(0)] * len(coefficients)
    for n, coefficient in enumerate(coefficients):
        for k in range(1, n+1):
            result[n] += 2 * coefficient / k
            result[n-k] -= coefficient * Fraction(1+(-1)**k, k)
    return result


def _legendre_polynomials(max_degree):
    previous = []
    current = [Fraction(1)]
    for n in range(max_degree+1):
        yield current
        nxt = [Fraction(0)] + [(2*n+1)*c/(n+1) for c in current]
        for k, c in enumerate(previous):
            nxt[k] -= n*c/(n+1)
        previous, current = current, nxt


def _kernel_tail(distance):
    u = (-distance/2).exp()
    return ((1+u)/(1-u)).log()/2 + u.atan()


class ActualArchIdentityTests(unittest.TestCase):
    def test_divided_difference_has_legendre_eigenvalue_2_harmonic(self):
        harmonic = Fraction(0)
        for n, coefficients in enumerate(_legendre_polynomials(16)):
            if n:
                harmonic += Fraction(1, n)
            exact = _singular_action(coefficients)
            self.assertEqual(exact, [2*harmonic*c for c in coefficients])

    def test_elementary_kernel_tail_against_independent_integration(self):
        with ctx.workprec(256):
            left, right = arb(1)/3, arb(5)/2
            integrated = acb.integral(
                lambda s, _: (-s/2).exp() / (1-(-2*s).exp()),
                acb(left), acb(right),
            )
            elementary = _kernel_tail(left) - _kernel_tail(right)
            self.assertTrue(integrated.imag.contains(0))
            self.assertTrue(integrated.real.overlaps(elementary))
            self.assertTrue(integrated.real.rad() < arb("1e-60"))

    def test_kernel_boundary_constant_cancels_digamma_constants(self):
        with ctx.workprec(256):
            pi = arb.pi()
            b = (arb(1)/4).digamma() - pi.log()
            c = arb(2).log() + pi/4
            expected = -arb.const_euler() - (2*pi).log()
            self.assertTrue((b+2*c).overlaps(expected))


if __name__ == "__main__":
    unittest.main()
