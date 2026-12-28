"""Independent low-degree checks on both sides of the contact at 25."""

import unittest

from flint import arb, ctx
from NUMERIA_V186S37.physical_probes import (
    arch_low_pair,
    correlation_polynomial,
    normalization,
    polynomial,
)
from certify import ball, components, moments, spatial_gram
from fast_rows import translation_rows
import spatial
import widthcap
import window


class Contacts(unittest.TestCase):
    def check_pair(self, a, b):
        for value in (a, b):
            self.assertTrue(value.is_finite() and value.rad() < arb((1, -105)))
        self.assertTrue(a.overlaps(b))

    def test_head_entries(self):
        for tag, width in window.WIDTHS.items():
            with window.geometry(tag), ctx.workprec(1152):
                shifts = [
                    (arb(q).log() / ball(width), arb(r).log() / arb(q).sqrt())
                    for q, r in window.terms(width)
                ]
                powers = widthcap.support(width)
                for p in (0, 1):
                    with self.subTest(tag=tag, parity=p):
                        modes = list(range(p, p + 10, 2))
                        common, _ = moments(width, 2 * modes[-1], reflected=True)
                        arch, ar, _ = components(width, modes, p, shifts, common)
                        rows = translation_rows(width, modes, p, len(modes))
                        for i, m in enumerate(modes):
                            for j, n in enumerate(modes):
                                # Integrate the monomials in the signed contact
                                # directly, independently of the S44 convolution.
                                coeff = list(map(ball, correlation_polynomial(m, n)))
                                entry = (
                                    2
                                    * normalization(m, n)
                                    * sum(
                                        arb(r).log()
                                        / arb(q).sqrt()
                                        * polynomial(coeff, arb(q).log() / ball(width))
                                        for q, r in powers
                                    )
                                )
                                self.check_pair(ar[i, j], entry)
                                self.check_pair(rows[i, j], entry)
                                if j <= i < 3:
                                    # S37 uses an adaptive integral for this block.
                                    with ctx.workprec(192):
                                        direct = arch_low_pair(width, m, n)
                                    self.check_pair(arch[i, j], direct)

    def test_spatial_grams(self):
        for tag, width in window.WIDTHS.items():
            with window.geometry(tag), ctx.workprec(1152):
                shifts = [
                    (arb(q).log() / ball(width), arb(r).log() / arb(q).sqrt())
                    for q, r in widthcap.support(width)
                ]
                for p in (0, 1):
                    with self.subTest(tag=tag, parity=p):
                        modes = list(range(p, p + 16, 2))
                        gauss, info = spatial_gram(shifts, modes)
                        primitive, meta = spatial.spatial_gram(shifts, modes, 768)
                        self.assertEqual(info["pieces"], 29 if tag == "post25" else 27)
                        self.assertEqual(meta["signed_shifts"], info["pieces"] - 1)
                        for a, b in zip(
                            gauss.entries(), primitive.entries(), strict=True
                        ):
                            self.check_pair(a, b)


if __name__ == "__main__":
    unittest.main()
