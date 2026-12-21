"""Exact checks for the fixed-parity band calculation."""

from fractions import Fraction as F
import unittest

from flint import arb, ctx
from NUMERIA_V186S31.certify import ball
from NUMERIA_V186S43.structural import bands as s43_bands

from .bands import band_floors, bands


WIDTH = F(
    1567747107964574845403376415905098059221190157420217870999317688741496622992424149099200547,
    10**90,
)


class BandTest(unittest.TestCase):
    def test_simultaneous_gain_and_projection_indices(self):
        reference = (F("0.65752"), F("0.65799"))
        conservative = ((F("0.65750"), F("1.0341"), F("1.3218")),
                        (F("0.65797"), F("1.0346"), F("1.3223")))
        for bits in (384, 512):
            with ctx.workprec(bits):
                for p, d in enumerate(reference):
                    with self.subTest(bits=bits, parity=p):
                        old_near, old_mid, old_far, _ = s43_bands(WIDTH, p, ball(d))
                        near, mid, far, meta = bands(WIDTH, p, ball(d))
                        for actual, old, minimum in zip(
                            (near, mid, far), (old_near, old_mid, old_far), conservative[p], strict=True
                        ):
                            self.assertTrue(actual > old)
                            self.assertTrue(actual > ball(minimum))
                            self.assertTrue(1/old > 1/actual)
                        self.assertEqual(meta["middle_start_degree"], 3124 + p)
                        self.assertEqual(meta["far_start_degree"], 4148 + p)
                        self.assertEqual(meta["frequencies"], [1950, 2600])
                        self.assertEqual(meta["Young_theta"], "1/65536")

    def test_two_independent_concentrations(self):
        floors = band_floors(arb(2), arb(1), arb(2), arb(1)/16, arb(1)/64, arb(1)/4)
        self.assertEqual(floors, (arb(3)/2, arb(39)/16, arb(231)/64))

    def test_invalid_or_nonpositive_bounds_are_rejected(self):
        with self.assertRaises(ArithmeticError):
            band_floors(arb(1), arb(2), arb(1), arb(0), arb(0), arb(1)/4)
        with self.assertRaises(ArithmeticError):
            band_floors(arb(1), arb(1), arb(4), arb(0), arb(0), arb(1)/4)
        with self.assertRaises(ArithmeticError):
            bands(WIDTH, 2, arb(1))


if __name__ == "__main__":
    unittest.main()
