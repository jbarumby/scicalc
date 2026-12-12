from unittest import TestCase

from .compare_routes import compare_block


class RouteComparisonTests(TestCase):
    def test_dyadic_endpoints_with_different_exponents(self):
        first = [[[["-2", -1], ["1", 0]], [["1", 0], ["2", 0]], [["3", 0], ["4", 0]]]]
        second = [[[["-1", 0], ["2", -1]], [["0", 0], ["3", 0]], [["1", 0], ["2", 0]]]]
        result = compare_block(first, second, 1, 3)
        self.assertEqual(result["equal_endpoints"], 1)
        self.assertEqual(result["cylindrical_inside_spherical"], 2)
        self.assertEqual(result["spherical_inside_cylindrical"], 1)
        self.assertEqual(result["overlapping"], 2)
        self.assertEqual(result["disjoint_indices"], [[0, 2]])
        self.assertEqual(result["max_width_cylindrical_exact"], "2")
        self.assertEqual(result["max_width_spherical_exact"], "3")
