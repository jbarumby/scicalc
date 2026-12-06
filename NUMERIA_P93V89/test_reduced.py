"""Directed checks of the change of basis and reported restricted head."""

from fractions import Fraction as F
from pathlib import Path
import json
import unittest

from flint import arb_mat, ctx

from .basis import ball, embedding, orthonormalize
from .mixed import trace_bound
from .reduced import replay


class ReducedTests(unittest.TestCase):
    def test_congruence_has_the_correct_order(self):
        with ctx.workprec(192):
            factor = arb_mat([[2, 0], [1, 3]])
            raw = arb_mat([[3, 1], [1, 4]])
            got = orthonormalize(raw, factor)
            exact = arb_mat([[ball(F(3, 4)), ball(F(-1, 12))],
                             [ball(F(-1, 12)), ball(F(5, 12))]])
            self.assertTrue(all(got[i, j].overlaps(exact[i, j]) for i in range(2) for j in range(2)))

    def test_enriched_embedding_keeps_old_localization_projection(self):
        with ctx.workprec(192):
            upper, lower = embedding(arb_mat([[5]]), arb_mat([[4]]), arb_mat([[3]]))
            self.assertTrue(upper[0, 0].overlaps(ball(F(3, 5))))
            self.assertTrue(lower[0, 0].overlaps(ball(F(4, 5))))
            self.assertTrue((upper[0, 0]**2+lower[0, 0]**2).contains(1))

    def test_oscillatory_trace_covers_both_parities_and_enlarged_prefix(self):
        cells = [(72000, 1_250_000), (80000, 427_000)]
        width = F(15677, 10000)
        self.assertGreater(trace_bound(cells, width, 400, 0), trace_bound(cells, width, 200, 0))
        self.assertGreater(trace_bound(cells, width, 600, 1), trace_bound(cells, width, 600, 0))

    def test_integrated_reduced_certification_scopes(self):
        fixture = Path(__file__).with_name("reduced.json")
        result = replay()
        self.assertEqual(result, json.loads(fixture.read_bytes()))
        self.assertTrue(result["both_parities_reduced_head_certified"])
        self.assertFalse(result["legendre_moment_joint_head_certified"])
        for row in result["refined_block_68_density"]:
            self.assertGreater(F(row["lower_form_test"]["floor_lower_exact"]), F(28, 1000))
            self.assertLess(F(row["ordinary_spectral_norm_upper_exact"]), F(16, 1000))


if __name__ == "__main__":
    unittest.main()
