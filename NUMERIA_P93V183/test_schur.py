"""Directed reference cases for the V183 shifted Schur kernel."""

from fractions import Fraction as F
import unittest

from flint import arb, arb_mat, ctx

from NUMERIA_P93V183.schur import (Blocks, CANDIDATE_SHIFT, HISTORIC_RESERVE, HISTORIC_SHIFT,
                    certify_shifted, comparison_bound, congruence, lattice_matrix, legacy_shifted_slack)


def decode(pair):
    return F(int(pair[0]))*F(2)**pair[1]


class ShiftedSchurTests(unittest.TestCase):
    def test_fixed_dyadic_residual_plus_debit(self):
        data = Blocks(arb_mat([[4]]),arb_mat([[1]]),arb_mat([[3]]))
        report = certify_shifted(data,F(1),debit=F(1,2),y=arb_mat([[arb((1,-1))]]))
        self.assertEqual(report['status'],'certified')
        self.assertEqual(decode(report['residual_norm_upper_dyadic']),F(1,4))
        self.assertGreater(decode(report['shifted_schur_floor_lower_dyadic']),F(1))
        self.assertGreater(decode(report['extra_coordinate_slack_lower_dyadic']),F(0))

    def test_metric_cross_shift_is_not_omitted(self):
        data = Blocks(arb_mat([[2]]),arb_mat([[0]]),arb_mat([[2]]))
        half = arb((1,-1))
        metric = Blocks(arb_mat([[1]]),arb_mat([[half]]),arb_mat([[1]]))
        self.assertEqual(certify_shifted(data,F(5,4),metric=metric)['status'],'certified')
        wrong_if_ignored = certify_shifted(data,F(3,2),metric=metric)
        self.assertEqual(wrong_if_ignored['status'],'inconclusive')
        self.assertEqual(wrong_if_ignored['stage'],'shifted residual Schur')

    def test_cross_is_primed_exactly_once_for_nondiagonal_R(self):
        with ctx.workprec(192):
            r = arb_mat([[2,1],[1,1]])
            a,d = arb_mat([[3,0],[0,2]]),arb_mat([[5]])
            b = arb_mat([[1],[2]])
            first,metric = congruence(Blocks(a,b,d),r)
            second,second_metric = congruence(Blocks(a,first.cross,d),r,cross_is_primed=True)
            self.assertEqual(first.cross,arb_mat([[4],[3]]))
            self.assertEqual(first.cross,second.cross)
            self.assertEqual(metric.leading,second_metric.leading)
            self.assertEqual(metric.leading,r.transpose()*r)
            rational,_ = congruence(Blocks(a,b,d),[[F(1,3),1],[1,1]])
            self.assertTrue(rational.cross[0,0].overlaps(arb(7)/3))

    def test_singular_exact_R_is_rejected(self):
        data = Blocks(arb_mat([[3,0],[0,2]]),arb_mat([[1],[2]]),arb_mat([[5]]))
        for r in (arb_mat([[1,2],[2,4]]), [[1,F(1,3)],[0,0]]):
            with self.assertRaisesRegex(ValueError,'singular exact R'):
                congruence(data,r)

    def test_directed_cholesky_for_non_diagonally_dominant_block(self):
        a = arb_mat([[1,2],[2,5]])
        data = Blocks(a,arb_mat([[0],[0]]),arb_mat([[2]]))
        report = certify_shifted(data,F(1,16))
        self.assertEqual(report['status'],'certified')
        self.assertIn('Cholesky',report['leading_method'])

    def test_invalid_debit_or_inexact_Y_is_rejected(self):
        blocks = Blocks(arb_mat([[4]]),arb_mat([[1]]),arb_mat([[3]]))
        with self.assertRaisesRegex(ValueError,'debit'):
            certify_shifted(blocks,F(0),debit=-1)
        with self.assertRaisesRegex(ValueError,'fixed dyadic'):
            certify_shifted(blocks,F(0),y=arb_mat([[arb(0,arb((1,-20)))]]))

    def test_exact_historical_threshold_and_clipped_multiplier(self):
        self.assertEqual(CANDIDATE_SHIFT-HISTORIC_SHIFT,F(1,16384))
        self.assertEqual(HISTORIC_RESERVE,F(1,16384))
        self.assertEqual(legacy_shifted_slack(3,4,1,2,F(1,2)),F(5,2))
        self.assertEqual(legacy_shifted_slack(3,4,3,2,F(1,2)),F(3,2))

    def test_lattice_decoder_orders_endpoints(self):
        x = lattice_matrix([[['1','2']]],4)[0,0]
        self.assertTrue(x.contains(arb((1,-4))) and x.contains(arb((1,-3))))
        with self.assertRaisesRegex(ValueError,'reversed'):
            lattice_matrix([[['2','1']]],4)

    def test_lattice_input_retains_width_and_enforces_precision_ceiling(self):
        lo = (2**768)//3
        with ctx.workprec(64):
            data = lattice_matrix([[[lo,lo+1]]])
        with ctx.workprec(768):
            self.assertLess(data[0,0].rad().upper(),arb((1,-760)))
        with self.assertRaisesRegex(ValueError,'768'):
            lattice_matrix([[[0,1]]],bits=769)
        h = Blocks(arb_mat([[4]]),arb_mat([[1]]),arb_mat([[3]]))
        with self.assertRaisesRegex(ValueError,'768'):
            certify_shifted(h,F(0),bits=769)
        with self.assertRaisesRegex(ValueError,'declared precision'):
            certify_shifted(h,F(0),y=arb_mat([[arb((2**769+1,-770))]]))

    def test_reference_difference_uses_already_primed_coordinates(self):
        d = arb((1,-17))
        ref = Blocks(arb_mat([[1]]),arb_mat([[0]]),arb_mat([[1]]))
        new = Blocks(arb_mat([[1]]),arb_mat([[d]]),arb_mat([[1-d]]))
        result = comparison_bound(new,ref)
        self.assertEqual(decode(result['coordinate_operator_error_upper_dyadic']),F(1,65536))
        self.assertTrue(result['strictly_within_historical_reserve'])


if __name__ == '__main__':
    unittest.main()
