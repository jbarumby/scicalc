from fractions import Fraction
from unittest import TestCase

from .include_omissions import add_dyadics, aligned_diagonal, dyadic_cross, exact_pair, joint_upper, lattice


class DirectInclusionTests(TestCase):
    def test_signed_dyadic_sum_and_negative_outward_rounding(self):
        self.assertEqual(add_dyadics((1,-3000), (-3,-3000)), (-1,-2999))
        self.assertEqual(add_dyadics((1,-3000), (-1,-3000)), (0,0))
        self.assertEqual(lattice((-19,-8), 4), -2)
        self.assertEqual(lattice((-19,-8), 4, upper=True), -1)
        with self.assertRaisesRegex(ValueError, "reversed"):
            exact_pair([["2",0], ["1",0]])

    def test_signed_congruence_and_symmetric_enclosure(self):
        factor = {"dimension":2, "R_upper_triangular_exact_dyadic":[["1",0], ["-1",0], ["2",0]]}
        raw = [[((1,0),(2,0))], [((3,0),(4,0))]]
        s = 1 << 768
        self.assertEqual(dyadic_cross(factor, raw), [[(s, 2*s)],[(4*s, 7*s)]])
        self.assertEqual(aligned_diagonal([
            [((1,0),(1,0)), ((0,0),(2,0))],
            [((1,0),(3,0)), ((2,0),(2,0))],
        ]), [[(s,s),(s,2*s)],[(s,2*s),(2*s,2*s)]])

    def test_correlated_norm_uses_both_signs(self):
        s = 1 << 768
        for sign in (1,-1):
            upper, method, _ = joint_upper([[(s,s)]], [[(sign*s,sign*s)]], scale=10000)
            self.assertEqual(upper, Fraction(16181,10000))
            self.assertIn("both signs", method)
