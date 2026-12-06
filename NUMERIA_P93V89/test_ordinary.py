import json
from fractions import Fraction as F
from pathlib import Path
import unittest

from flint import arb, ctx

from NUMERIA_P93V40.bessel_energy import bessels_at_point
from NUMERIA_P93V85.prime23 import ball, trial_width
from NUMERIA_P93V88.gram import sample_kernel
from .ordinary import _matrix, _rest, _riccati_pair, _signed_series, _spectral_upper


def _convert(pair):
    return int(pair[0])*F(2)**pair[1]


class OrdinaryDebitTests(unittest.TestCase):
    def test_truncated_spherical_sum_against_complementary_wronskian(self):
        with ctx.workprec(192):
            a = ball(trial_width())
            t, s = F(5000), F(5270)
            x, y = a*ball(t), a*ball(s)
            first, second = (_riccati_pair(z) for z in (x, y))
            jx = bessels_at_point(x.mid(), 1199)
            jy = bessels_at_point(y.mid(), 1199)
            dx, dy = arb(0, (x.rad()/2).upper()), arb(0, (y.rad()/2).upper())
            for p in (0, 1):
                projection = sum(((2*n+1)*(jx[n]+dx)*(jy[n]+dy)
                                  for n in range(p, 1200, 2)), arb(0))
                direct = sample_kernel(a, t, s, p)-2*a*projection/arb.pi()
                minus, plus = 1/ball(t-s), 1/ball(t+s)
                candidate = (first[1]*second[0]*(minus+(-1)**p*plus)
                             -first[0]*second[1]*(minus-(-1)**p*plus))/arb.pi()
                self.assertTrue(direct.overlaps(candidate))

    def test_signed_series_and_geometric_tail_for_both_denominators(self):
        with ctx.workprec(192):
            t, c, offset = arb(10), arb(6), arb(1)/2
            for p in (0, 1):
                two = _signed_series(1/(t-c), 1/(t+c), p)
                bound = _rest(offset, t-c, t+c, arb(1))
                for sign, vector in zip((1, -1), two, strict=True):
                    truncated = sum((offset**j*vector[j,0] for j in range(vector.nrows())), arb(0))
                    exact = 1/(t-c-offset)+sign*(-1)**p/(t+c+offset)
                    self.assertLess(abs(exact-truncated), bound)

    def test_recorded_signed_matrices_and_final_debit(self):
        report = json.loads(Path(__file__).with_name("ordinary.json").read_text())
        self.assertEqual(report["ordinary_cells"], 36990)
        self.assertEqual(report["direct_quadrature_cells"], 3416)
        omitted = _convert(report["omitted_trace_upper_dyadic"])
        error = _convert(report["active_quadrature_error_norm_upper_dyadic"])
        self.assertLess(omitted, F(1, 256))
        self.assertLess(error, F("0.00003421"))
        with ctx.workprec(report["working_precision_bits"]):
            for result in report["parities"]:
                recorded = result["active_gauss_gram_dyadic_intervals"]
                self.assertTrue(all(recorded[i][j] == recorded[j][i]
                                    for i in range(12) for j in range(i)))
                # Reconstructing entry enclosures may enlarge the original
                # balls. Verify at a slightly wider, fixed spectral threshold.
                self.assertLess(_spectral_upper(_matrix(recorded)), ball("0.01181"))
                self.assertLess(_convert(result["full_ordinary_spectral_upper_dyadic"]),
                                F("0.01574"))


if __name__ == "__main__":
    unittest.main()
