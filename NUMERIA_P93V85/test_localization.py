"""Independent covariance integral and exact Young-reduction checks."""

import unittest
from fractions import Fraction
from math import cos, pi, sin

import numpy as np
from flint import arb, ctx
from scipy.integrate import quad

from NUMERIA_P93V81.localization import CROSS_SCALE, CellMeanKernel, exact_schur

from .localization import _mean_fourier_legendre, trace_covariance, reduce_young


class LocalizationTests(unittest.TestCase):
    def test_residual_trace_matches_physical_integral(self):
        width, cell, mass = Fraction(19, 13), 7, Fraction(1, 9)
        with ctx.workprec(192):
            observed = trace_covariance([cell], [mass], CellMeanKernel(width))
        t = (cell+0.5)/16
        for parity, sign in (('even', 1), ('odd', -1)):
            with self.subTest(parity=parity):
                def variance(x):
                    sinc = sin(x/32)/(x/32) if x else 1
                    diagonal_sinc = sin(x/16)/(x/16) if x else 1
                    return (1+sign*cos(2*t*x)*diagonal_sinc - (1+sign*cos(2*t*x))*sinc**2)/pi

                integral, _ = quad(variance, 0, float(width), epsabs=1e-14)
                self.assertGreater(observed[parity], 0)
                self.assertAlmostEqual(float(observed[parity]), float(mass)*integral, places=14)

    def test_factor_change_is_safe_in_both_parities(self):
        matrix = np.array([[0, CROSS_SCALE//32], [CROSS_SCALE//32, 0]], dtype=np.int64)
        diagonals = {'even': [Fraction(2, 3), Fraction(1, 10)], 'odd': [Fraction(1, 4), Fraction(3, 5)]}
        weights = {'even': [1, 2], 'odd': [3, 1]}
        start = [8, 3]
        target = Fraction(1)
        reduced = reduce_young(matrix, diagonals, start, weights, [Fraction(2), Fraction(1)], target)
        self.assertEqual(reduced, [4, 3])
        for parity, diagonal in diagonals.items():
            cap, _ = exact_schur(matrix, diagonal, reduced, weights[parity])
            self.assertLessEqual(cap, target)
        self.assertGreater(exact_schur(matrix, diagonals['even'], [3, 3], weights['even'])[0], target)
        self.assertGreater(exact_schur(matrix, diagonals['odd'], [4, 2], weights['odd'])[0], target)

    def test_cell_legendre_replay_encloses_two_exact_primitives(self):
        width, cell = Fraction(19, 13), 72000
        with ctx.workprec(192):
            averages = next(_mean_fourier_legendre([cell], width, 1))
            a = arb(width.numerator)/width.denominator
            x, y = a*cell/16, a*(cell+1)/16
            actual_0 = (2*a/arb.pi()).sqrt()*(y.si()-x.si())/(y-x)
            actual_1 = (6*a/arb.pi()).sqrt()*(x.sin()/x-y.sin()/y)/(y-x)
            self.assertTrue(averages[0].contains(actual_0))
            self.assertTrue(averages[1].contains(actual_1))


if __name__ == '__main__':
    unittest.main()
