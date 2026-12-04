"""Checks of the directed exploratory bounds for the prime-23 window."""

from fractions import Fraction as F
import json
from pathlib import Path
from unittest import TestCase

from flint import arb, ctx

from .prime23 import A_HI, A_LO, MODES, OMEGA, STOP, proposal_counts, run, trial_width


def exact_dyadic(pair):
    return int(pair[0])*F(2)**pair[1]


class Prime23Tests(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = run()

    def test_activation_and_independent_scalar_margins(self):
        a = trial_width()
        self.assertTrue(A_LO < a < A_HI)
        with ctx.workprec(384):
            width = arb(a.numerator)/a.denominator
            self.assertLess(arb(23).log(), 2*width)
            self.assertLess(2*width, arb(25).log())
        data = self.result['scalar']
        self.assertEqual(data['proposed_table_stop'], STOP)
        self.assertEqual(data['edge_frequency_cutoff'], OMEGA)
        self.assertGreater(exact_dyadic(data['eventual_no_deficit_margin_lower_dyadic']), F(1, 200))
        self.assertGreater(exact_dyadic(data['edge_binet_margin_lower_dyadic']), F(9, 100))
        self.assertLess(exact_dyadic(data['old_50000000_cutoff_margin_upper_dyadic']), -1)

    def test_quadrature_and_conditional_cut(self):
        data = self.result['quadrature']
        self.assertEqual(data['panel_counts_near_far'], [64, 281])
        self.assertEqual(data['order'], 120)
        expected = F(16, 3*4**240)*(16*100+(4500-16)*10**41)
        self.assertEqual(F(data['entry_error_upper_exact']), expected)
        self.assertEqual(F(data['operator_norm_error_upper_exact']), MODES*expected)
        schur = self.result['conditional_schur']
        self.assertEqual(F(schur['assumed_localization_cap_exact']), F(49, 25))
        self.assertGreater(exact_dyadic(schur['tail_floor_lower_dyadic']), F(39, 1000))
        self.assertLess(F(schur['total_concentration_upper_exact']), F('6.326e-48'))
        self.assertLess(exact_dyadic(schur['total_schur_norm_debit_upper_dyadic']), F('7.029e-44'))
        self.assertLess(exact_dyadic(schur['elimination_norm_upper_dyadic']), F('1.326e-21'))

    def test_projected_obstruction_in_each_parity(self):
        witness = self.result['deficit_witness']
        self.assertEqual(witness['cells'], 288)
        self.assertEqual(witness['removed_first_modes_per_parity'], 600)
        observed = exact_dyadic(witness['complement_norm_lower_dyadic'])
        self.assertGreater(observed, F('1.9512'))
        self.assertGreater(observed, F(witness['excludes_reusing_localization_cap_exact']))
        self.assertGreater(observed, F(witness['excludes_proposed_localization_cap_exact']))
        self.assertGreater(exact_dyadic(witness['pointwise_young_32_deficit_norm_lower_dyadic']), 2)
        self.assertGreater(exact_dyadic(witness['pointwise_young_223_deficit_norm_lower_dyadic']), F(49, 25))
        self.assertEqual(set(witness['parity_complement_norm_lower_dyadic']), {'even', 'odd'})
        self.assertLess(max(exact_dyadic(x) for x in witness['parity_projection_norm_debit_upper_dyadic'].values()),
                        F('0.01928'))
        self.assertEqual(F(witness['cell_weight_sum_exact']), F('4.13053280078125'))

    def test_local_rank_one_deflation(self):
        data = self.result['deficit_witness']['local_rank_one_deflation']
        trace = exact_dyadic(data['trace_upper_dyadic'])
        self.assertLess(trace, F('2.08528'))
        head_debit = min(exact_dyadic(x) for x in data['parity_removed_head_trace_lower_dyadic'].values())
        self.assertGreater(head_debit, F('0.02183'))
        self.assertLess(exact_dyadic(data['residual_norm_upper_dyadic']), F('0.11222'))

    def test_archive_and_unproven_scope(self):
        archive = Path(__file__).with_name('prime23.json')
        self.assertEqual(self.result, json.loads(archive.read_text(encoding='ascii')))
        for key in ('full_deficit_table_certified', 'localization_cap_certified', 'matrix_built', 'crossing_certified'):
            self.assertIs(self.result[key], False)
        with self.assertRaises(ValueError):
            proposal_counts(STOP+1)
