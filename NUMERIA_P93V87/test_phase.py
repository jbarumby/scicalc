"""Independent directed checks of phase reduction and pairwise kernel caps."""

from fractions import Fraction as F
import random
import unittest

from flint import arb, ctx
import numpy as np

from NUMERIA_P93V85.prime23 import trial_width

from .phase import (
    CROSS_SCALE, ENDPOINT, KERNEL_SCALE, LUT_SCALE, MAX_INT64, PI_LO, WIDTH_HIGH,
    PhaseUpper, cross_bounds, lookup_values,
)


def a(q):
    q = F(q)
    return arb(q.numerator)/q.denominator


class PhaseTests(unittest.TestCase):
    def test_every_table_bin_against_arb(self):
        with ctx.workprec(192):
            for j, upper in enumerate(lookup_values()):
                if j == 0:
                    self.assertEqual(upper, 0)
                elif j <= 3*LUT_SCALE//2:
                    self.assertTrue(a(F(j, LUT_SCALE)).sin() < a(F(upper, KERNEL_SCALE)), j)
                else:
                    self.assertEqual(upper, KERNEL_SCALE)

    def test_large_phase_and_approximate_multiples_of_pi(self):
        rng = random.Random(8719)
        for width in (trial_width(), WIDTH_HIGH-F(1, 10**10)):
            phase = PhaseUpper(width, ENDPOINT)
            self.assertLess(phase.integer_caps["rounded_phase"], MAX_INT64)
            large = [2*ENDPOINT-rng.randrange(30) for _ in range(25)]
            rough_pi_points = [round(float(F(355, 113)*16*n/width))
                               for n in (2, 100, 75_005, 7_678_433)]
            distances = np.array([1, 2, 15, 31, 32, 500]+large+rough_pi_points
                                 + [rng.randrange(1, ENDPOINT) for _ in range(50)], dtype=np.int64)
            with ctx.workprec(192):
                for d, cap in zip(distances.tolist(), phase(distances).tolist(), strict=True):
                    for position in (0, 1, 2, 3, 4):
                        t = a(F(2*d+position, 32))
                        self.assertTrue(abs((a(width)*t).sin())/t <= a(F(cap, KERNEL_SCALE)))

    def test_weighted_cross_caps_against_interval_rectangle_integrals(self):
        width = trial_width()
        left = np.array([84258, 84259, 84511, 84512, 84989], dtype=np.int64)
        bounds = np.array([0, 2, 4, 5], dtype=np.int64)
        masses = [F(3, 100), F(5, 100), F(7, 100), F(11, 100), F(2, 100)]
        result = cross_bounds(left, bounds, masses, width)
        self.assertTrue(np.array_equal(result, result.T))
        self.assertTrue(np.all(result.diagonal() == 0))
        with ctx.workprec(192):
            w = a(width)
            for i, j in ((0, 1), (0, 2), (1, 2)):
                for parity in (-1, 1):
                    actual = arb(0)
                    for t in range(bounds[i], bounds[i+1]):
                        for u in range(bounds[j], bounds[j+1]):
                            for h in range(8):
                                x = arb((16*int(left[t])+2*h+1, -8), (1, -8))
                                for k in range(8):
                                    y = arb((16*int(left[u])+2*k+1, -8), (1, -8))
                                    difference, reflection = x-y, x+y
                                    raw = (w*difference).sin()/difference
                                    raw += parity*(w*reflection).sin()/reflection
                                    actual += a(masses[t]*masses[u]/64)*(raw/arb.pi())**2
                    bound = a(F(int(result[i, j]), CROSS_SCALE)/PI_LO)
                    self.assertTrue(actual.upper() < bound**2, (i, j, parity))

    def test_bad_width_distance_and_mass_are_rejected(self):
        with self.assertRaisesRegex(ArithmeticError, "half-width"):
            PhaseUpper(F(3, 2), ENDPOINT)
        with self.assertRaisesRegex(ArithmeticError, "endpoint"):
            PhaseUpper(trial_width(), ENDPOINT+1)
        phase = PhaseUpper(trial_width(), 100)
        for bad in ([0], [201], [MAX_INT64]):
            with self.assertRaisesRegex(ArithmeticError, "distances"):
                phase(np.array(bad, dtype=np.int64))
        with self.assertRaisesRegex(ArithmeticError, "mass units"):
            cross_bounds(np.array([10, 100], dtype=np.int64),
                         np.array([0, 1, 2], dtype=np.int64), [F(1), F(10**40)], trial_width())


if __name__ == "__main__":
    unittest.main()
