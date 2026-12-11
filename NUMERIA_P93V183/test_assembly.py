"""Checks of the directed V183 metric and conditional edge debit."""

from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from flint import arb, arb_mat

from NUMERIA_P93V183.assembly import (
    RESERVE, append_scalar_terms, edge_report, historical_scalar_report, metric, metric_report,
)


def exact(pair):
    return int(pair[0])*F(2)**pair[1]


class AssemblyChecks(TestCase):
    def test_metric_rank_reduction(self):
        J = arb_mat([[arb(1)/2], [arb(1)/4]])
        G, floor, cap = metric(J)
        self.assertEqual(cap, arb(5)/16)
        self.assertEqual(floor, arb(11)/16)
        self.assertEqual(G, arb_mat([[arb(3)/4, -arb(1)/8], [-arb(1)/8, arb(15)/16]]))
        with self.assertRaisesRegex(ArithmeticError, 'positive complement metric'):
            metric(arb_mat([[2], [0]]))

    def test_archived_J_and_provenance(self):
        result = metric_report()
        self.assertTrue(result['metric_verified_on_published_V126_J'])
        self.assertFalse(result['same_J_as_v182_verified'])
        self.assertEqual([r['parity'] for r in result['parities']], [0, 1])
        for row, cap in zip(result['parities'], ('0.9669', '0.9618'), strict=True):
            self.assertGreater(exact(row['metric_lower_dyadic']), F(cap))
            self.assertEqual(row['dimension'], 50)
        with TemporaryDirectory() as tmp:
            damaged = Path(tmp)/'responses.json'
            damaged.write_text('{}')
            with self.assertRaisesRegex(ArithmeticError, 'V126 response bytes'):
                metric_report(damaged)

    def test_edge_is_conditional_and_charged_where_missing(self):
        row = edge_report()
        self.assertLess(F(row['conditional_cross_and_tail_norm_upper_exact']), F('1e-11'))
        self.assertFalse(row['historical_v97_edge_coefficient_source_replayed'])
        self.assertFalse(row['actual_v120_R_cap_independently_replayed'])
        self.assertTrue(row['old_head_edge_debit_remains_in_place'])


    def test_scalar_is_added_only_to_trailing_block(self):
        head, cross, trailing = (arb_mat([[v]]) for v in (4, 2, 3))
        blocks, gram = append_scalar_terms(head, cross, trailing, arb_mat([[0]]), 1, F(1, 32))
        exact_shifted = 5-RESERVE[1]-F(1, 32)
        exact_ball = arb(exact_shifted.numerator)/exact_shifted.denominator
        self.assertTrue(blocks.trailing[0,0].overlaps(exact_ball))
        self.assertEqual(gram, arb_mat([[1]]))
        self.assertEqual(blocks.leading, head)
        self.assertEqual(blocks.cross, cross)

    def test_authenticated_v97_loss_and_joint_geometry(self):
        data = historical_scalar_report(metric_report())
        self.assertTrue(data['head_loss_already_embedded'])
        self.assertFalse(data['v182_scalar_binding_verified'])
        first, second = data['sectors']
        self.assertNotEqual(first['historical_fixed_head_loss_exact'], second['historical_fixed_head_loss_exact'])
        for row in data['sectors']:
            self.assertGreater(F(row['scalar_block_floor_if_same_operator_exact']), F(44, 1000))
