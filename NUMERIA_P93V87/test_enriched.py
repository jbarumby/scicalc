import unittest
from fractions import Fraction as F

from flint import acb, arb, arb_mat, ctx

from .enriched import (
    _cholesky, _configured_head_obstruction, _corrected_gram, ball, edge_action,
    prime_terms, raw_gram, source_groups, trial_width,
)


def _dyadic(pair):
    return F(int(pair[0])) * F(2)**pair[1]


class EnrichedBasisTests(unittest.TestCase):
    def test_raw_gram_against_integrals_in_physical_space(self):
        blocks = (((F(1), F(2), F(3, 2)),), ((F(5, 2), F(3), F(5, 4)),))
        with ctx.workprec(192):
            a = arb(1)
            for parity in (0, 1):
                gram = raw_gram(a, blocks, parity)

                def source(x, index):
                    l, r, w = map(ball, blocks[index][0])
                    if parity == 0:
                        value = r*(r*x).sinc()-l*(l*x).sinc()
                    else:
                        value = (r-l)*(((r+l)/2)*x).sin()*(((r-l)/2)*x).sinc()
                    return w*value/arb.pi().sqrt()

                for i, j in ((0, 0), (0, 1), (1, 1)):
                    direct = acb.integral(lambda x, analytic: source(x, i)*source(x, j),
                                          -a, a, rel_tol=arb("1e-42"))
                    self.assertTrue(direct.imag.contains(0))
                    self.assertTrue(gram[i, j].overlaps(direct.real))

    def test_edge_action_against_direct_sinc_integral(self):
        with ctx.workprec(192):
            a, omega, frequency = arb(5)/4, arb(11), arb(3)/2
            actions = edge_action(a, frequency, omega)
            for p, value in enumerate(actions):
                def integrand(x, _analytic):
                    trig = (frequency*x).cos() if p == 0 else (frequency*x).sin()
                    return omega*(omega*(a-x)).sinc()*trig/(arb.pi()*arb.pi().sqrt())

                direct = acb.integral(integrand, -a, a, rel_tol=arb("1e-42"))
                self.assertTrue(direct.imag.contains(0))
                self.assertTrue(value.overlaps(direct.real))

    def test_ball_debit_keeps_exact_nearby_gram_and_positive_pivots(self):
        with ctx.workprec(192):
            proposal = arb_mat([[2, 1], [1, 0]])
            raw = arb_mat([[7, 2], [2, 5]])
            eps = arb(2)**-16
            result = _corrected_gram(raw, proposal, [eps, eps])
            nearby = proposal + arb_mat([[0, eps/2], [-eps/2, 0]])
            expected = raw - nearby*nearby.transpose()
            for i, j in ((0, 0), (0, 1), (1, 1)):
                self.assertTrue(result[i, j].contains(expected[i, j]))
            _, pivots = _cholesky(result)
            self.assertTrue(all(pivot > 1 for pivot in pivots))

    def test_exact_archived_block_selection(self):
        first, second, third = source_groups()
        self.assertEqual((len(first), len(second), len(third)), (18, 18, 17))
        self.assertEqual(first[0][0], F("5266.125"))
        self.assertEqual(second[0][0], F("6725.625"))
        self.assertEqual(third[0][0], F("10677.4375"))

    def test_archived_heavy_young_head_and_refined_diagonal(self):
        with ctx.workprec(256):
            a = ball(trial_width())
            block = source_groups()[0]
            for p in (0, 1):
                diagonal = raw_gram(a, (block,), p)[0, 0]
                witness = _configured_head_obstruction(a, block, diagonal, p, prime_terms())
                self.assertLess(_dyadic(witness["configured_head_rayleigh_upper_dyadic"]), F("-0.342"))
                self.assertLess(_dyadic(witness["coarse_head_upper_before_young_dyadic"]), F("-0.16"))
                lo, hi = map(_dyadic, witness["true_local_deficit_rayleigh_interval_dyadic"])
                self.assertGreater(lo, F("1.9745"))
                self.assertLess(hi, F("1.9964"))
                self.assertLess(_dyadic(witness["refined_head_upper_with_same_young_dyadic"]), F("-0.128"))


if __name__ == "__main__":
    unittest.main()
