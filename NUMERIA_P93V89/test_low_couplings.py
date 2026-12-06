"""Independent checks of the reduced component and Loewner couplings."""

from fractions import Fraction as F
import json
from pathlib import Path
from unittest import TestCase

from flint import arb, ctx

from NUMERIA_P93V40.bessel_energy import bessels_at_point
from NUMERIA_P93V85.prime23 import ball, trial_width
from NUMERIA_P93V88.gram import sample_kernel

from .low_couplings import LAST, SIZE, boundary_bessels, projected_kernel


HERE = Path(__file__).resolve().parent


def dyadic(pair):
    return int(pair[0])*F(2)**pair[1]


class LowCouplingsTests(TestCase):
    def test_telescope_matches_full_kernel_minus_finite_projection(self):
        with ctx.workprec(256):
            a = ball(trial_width())
            for t, u in ((F(84259, 16), F(44899, 10)), (F(170845, 16), F(900)), (F(84262, 16), F(27))):
                x, y = a*ball(t), a*ball(u)
                jx, jy = bessels_at_point(x.mid(), LAST+1), bessels_at_point(y.mid(), LAST+1)
                jx = [v+arb(0, (x.rad()/2).upper()) for v in jx]
                jy = [v+arb(0, (y.rad()/2).upper()) for v in jy]
                for p in (0, 1):
                    with self.subTest(t=t, u=u, p=p):
                        removed = sum(((2*n+1)*jx[n]*jy[n] for n in range(p, LAST+1, 2)), arb(0))
                        expected = sample_kernel(a, t, u, p)-2*a*removed/arb.pi()
                        actual = projected_kernel(a, ball(t), ball(u), jx[-2:], jy[-2:], p)
                        self.assertTrue(actual.overlaps(expected))
                        if u == 27:
                            for x0, y0 in zip(boundary_bessels(a, ball(u)),
                                               bessels_at_point(y.mid(), LAST+1)[-2:], strict=True):
                                self.assertTrue(x0.contains(y0))

    def test_signed_low_components_and_scope(self):
        data = json.loads((HERE/'low_couplings.json').read_text())
        self.assertEqual(data['discarded_legendre_modes_per_parity'], 600)
        self.assertEqual(data['orthonormalized_moment_dimension'], SIZE)
        self.assertEqual(data['panel_count'], 345)
        self.assertLess(F(data['regular_operator_analytic_remainder_exact']), F('4.572e-12'))
        for p, sector in enumerate(data['parities']):
            self.assertEqual(sector['parity'], p)
            self.assertEqual(sector['pole_sign'], (-1)**p)
            self.assertLess(dyadic(sector['edge_debit_norm_upper_dyadic']), F('1.231e-75'))
            self.assertLess(dyadic(sector['regular_matrix_row_sum_bound_with_remainder_dyadic']), F('.017'))
        self.assertFalse(data['crossing_certified'])

    def test_mixed_directional_enclosure(self):
        data = json.loads((HERE/'low_mixed.json').read_text())
        self.assertEqual(data['moment_dimension'], SIZE)
        self.assertEqual(data['quadrature_order'], 64)
        self.assertLess(F(data['squared_symbol_gram_operator_analytic_remainder_exact']), F('3e-10'))
        for p, sector in enumerate(data['parities']):
            self.assertEqual(sector['parity'], p)
            m = sector['squared_symbol_gram_before_analytic_expansion_dyadic_intervals']
            self.assertEqual((len(m), len(m[0])), (SIZE, SIZE))
            self.assertTrue(all(dyadic(m[i][i][0]) > 0 for i in range(SIZE)))
        self.assertFalse(data['crossing_certified'])
