"""Independent tests of the exact sparse correction and its Fourier sign."""

from fractions import Fraction as F
import unittest

from flint import arb, ctx

from NUMERIA_V186S41.high_arch import expansion
from NUMERIA_V186S43.defect import ball
from NUMERIA_V186S44.inverse_power import inverse_power_entries, normalized_entry


def one_primitive(width, polynomial):
    """Integrate a polynomial expressed in the unnormalized Legendre basis."""
    integrated = {}
    for n, value in polynomial.items():
        if n < 1:
            raise ArithmeticError("a clamped primitive requires positive degree")
        part = value * width / (2 * n + 1)
        integrated[n + 1] = integrated.get(n + 1, F(0)) + part
        integrated[n - 1] = integrated.get(n - 1, F(0)) - part
    return integrated


def direct_power(width, tail_degree, order):
    column = {tail_degree: F((-1) ** order)}
    for _ in range(2 * order):
        column = one_primitive(width, column)
    return column


def real_response(width, degree, t):
    z = ball(width) * t
    return (-1) ** (degree // 2) * (arb.pi() / (2 * z)).sqrt() * z.bessel_j(arb(degree) + arb(1) / 2)


class InversePowerTests(unittest.TestCase):
    def test_first_nonzero_boundary_bands_at_cut_1050(self):
        width = F(392, 250)
        weights, _ = expansion(20)
        for parity in (0, 1):
            first = 2100 + parity
            self.assertEqual(inverse_power_entries(width, parity, 1030, 20), {})
            first_entry = inverse_power_entries(width, parity, 1031, 20)
            expected = weights[19] * direct_power(width, first, 20)[first - 40]
            self.assertEqual(first_entry, {(first, first - 40): expected})

    def test_complete_boundary_against_two_single_primitives(self):
        width = F(392, 250)
        weights, _ = expansion(20)
        for parity in (0, 1):
            first = 2100 + parity
            actual = inverse_power_entries(width, parity, 1050, 20)
            self.assertLessEqual(len(actual), 210)
            self.assertTrue(all(n >= first and m < first and 0 < n - m <= 40 for n, m in actual))
            for tail in range(first, first + 40, 2):
                expected = {}
                minimum_power = (tail - first) // 2 + 1
                for j in range(minimum_power, 21):
                    for m, value in direct_power(width, tail, j).items():
                        if m < first:
                            expected[m] = expected.get(m, F(0)) + weights[j - 1] * value
                self.assertEqual({m: v for (n, m), v in actual.items() if n == tail},
                                 {m: v for m, v in expected.items() if v})

    def test_fixed_frequency_fourier_phase_and_normalization(self):
        width = F(8, 5)
        with ctx.workprec(256):
            for parity in (0, 1):
                tail = 16 + parity
                for order in (1, 2, 3):
                    col = direct_power(width, tail, order)
                    for frequency in (F(1, 2), F(3, 2), F(5)):
                        t = ball(frequency)
                        expected = real_response(width, tail, t) / (t ** (2 * order))
                        actual = sum((ball(v) * real_response(width, n, t) for n, v in col.items()), arb(0))
                        self.assertTrue(actual.overlaps(expected))
                (key, coefficient), = inverse_power_entries(width, parity, 8, 1, cut=8).items()
                n, m = key
                expected = ball(coefficient) * arb(2 * n + 1).sqrt() / arb(2 * m + 1).sqrt()
                self.assertTrue(normalized_entry(n, m, coefficient).overlaps(expected))

    def test_invalid_domain(self):
        with self.assertRaises(ValueError):
            inverse_power_entries(F(1), 0, 3, 3, cut=2)
        with self.assertRaises(ValueError):
            inverse_power_entries(F(1), 0, 2, 3, cut=2)
        with self.assertRaises(TypeError):
            inverse_power_entries(1.5, 0, 1050, 20)


if __name__ == "__main__":
    unittest.main()
