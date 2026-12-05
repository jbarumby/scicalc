"""Exact checks for V87 block comparison and grouping."""

from fractions import Fraction as F
import unittest

from .localization import HEAVY, LATTICE, _cap, _rank_three, _sqrt_upper, partition_frontier


class LocalizationTest(unittest.TestCase):
    def test_comparison_caps_round_outward(self):
        self.assertEqual(_cap(F(1, 2), F(1, 2), F(1, 16)), F(3, 4))
        uncoupled = _cap(F(1, 3), F(1, 2), F(0))
        self.assertLessEqual(F(1, 2), uncoupled)
        self.assertLess(uncoupled, F(1, 2)+F(1, 2*LATTICE))
        root = _sqrt_upper(F(2))
        self.assertGreaterEqual(root**2, 2)
        self.assertLess((root-F(1, LATTICE))**2, 2)

    def test_group_partition_preserves_all_three_supports(self):
        costs = ([[1], [7, 1]], [[2], [8, 2]], [[3], [9, 3]])
        frontier = partition_frontier(costs)
        self.assertEqual({rank: row[0] for rank, row in frontier.items()}, {3: 24, 4: 19, 5: 15, 6: 12})
        self.assertEqual(frontier[5][1], ((HEAVY[0], 0, 1), (HEAVY[0], 1, 2),
                                         (HEAVY[1], 0, 1), (HEAVY[1], 1, 2), (HEAVY[2], 0, 2)))

    def test_rank_three_can_use_strict_centered_reduction(self):
        raw = {'lambda': F(1), 'r': F(1, 10), 'f_squared': F(0)}
        result = _rank_three({'even': F(3, 2), 'odd': F(3, 2)}, {'even': raw, 'odd': raw},
                             F(1, 4), F(1, 64), F(2))
        self.assertEqual(result['parities']['even']['mixed_method'], 'centered')
        self.assertEqual(F(result['parities']['even']['mixed_squared_upper_exact']), F(1, 32))
        self.assertTrue(result['target_196_passed'])


if __name__ == '__main__':
    unittest.main()
