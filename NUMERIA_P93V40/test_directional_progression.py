"""Regression tests for Arb block extension and Schur elimination."""

from fractions import Fraction
import unittest

from flint import arb, arb_mat, ctx

from .assembly import band_gram, spectral_panel_sum
from .directional_assembly import _decode, _encode
from .directional_join import directional_join


class DirectionalProgressionTests(unittest.TestCase):
    def test_tiny_head_pivot_and_tiny_positive_schur(self):
        with ctx.workprec(768):
            tiny = arb(2)**-180
            matrix = arb_mat([[tiny, 0, tiny],
                              [0, 2, 1],
                              [tiny, 1, arb(1)/2 + tiny + tiny**2]])
            proof = directional_join(matrix, 2)
            self.assertEqual(proof["status"], "certified")
            mantissa, exponent = proof["schur_lower_operator"]["prefixes"][0][
                "absolute_margin_lower_dyadic"
            ]
            bound = Fraction(int(mantissa)) * Fraction(2)**exponent
            self.assertTrue(0 < bound <= Fraction(2)**-360)

    def test_singular_and_negative_schurs_are_distinguished(self):
        with ctx.workprec(384):
            singular = directional_join(arb_mat([[1, 2], [2, 4]]), 1)
            negative = directional_join(arb_mat([[1, 2], [2, 3]]), 1)
            self.assertEqual(singular["status"], "inconclusive_schur")
            self.assertEqual(negative["status"], "negative_direction")
            self.assertTrue(negative["joined_rayleigh_check"]["proven_negative"])

    def test_spectral_extension_overlaps_unsliced_reference(self):
        with ctx.workprec(384):
            full, error, count = spectral_panel_sum(4, order=8, panel_slice=slice(0, 2))
            first, error_one, count_one = spectral_panel_sum(
                4, order=8, panel_slice=slice(0, 1), inherited_modes=2,
            )
            second, error_two, count_two = spectral_panel_sum(
                4, order=8, panel_slice=slice(1, 2), inherited_modes=2,
            )
            self.assertEqual(error, error_one + error_two)
            self.assertEqual(count, count_one + count_two)
            for reference, left, right in zip(full, first, second, strict=True):
                rect = left + right
                for i in range(4):
                    for j in range(2):
                        self.assertTrue(rect[i, j].overlaps(reference[i, j+2]))

    def test_wronskian_extension_overlaps_full_reference(self):
        with ctx.workprec(384):
            endpoints = [(Fraction(1, 2), -1), (Fraction(5, 4), 1)]
            full = band_gram(endpoints, 4, batch_nodes=1)
            rect = band_gram(endpoints, 4, batch_nodes=1, inherited_modes=2)
            for reference, result in zip(full, rect, strict=True):
                for i in range(4):
                    for j in range(2):
                        self.assertTrue(result[i, j].overlaps(reference[i, j+2]))

    def test_worker_transport_encloses_original_balls(self):
        with ctx.workprec(512):
            matrix = arb_mat([[arb(17).sin(), arb(1)/17], [arb(2)**-250, 0]])
            revived = _decode(_encode(matrix))
            for old, new in zip(matrix.entries(), revived.entries(), strict=True):
                self.assertTrue(new.contains(old))


if __name__ == "__main__":
    unittest.main()
