"""Independent exact finite checks for the angular compression defect."""
from fractions import Fraction as F
from math import comb, factorial
import unittest

from defect import bounded_norm, defect_block, square_eigenvalue, verify_order


def legendre(n):
    result = [F(0)] * (n + 1)
    for k in range(n // 2 + 1):
        result[n - 2 * k] = F((-1)**k * comb(n, k) * comb(2 * n - 2 * k, n), 2**n)
    return result


def integrate_from_left(poly):
    result = [F(0)] + [coefficient / k for k, coefficient in enumerate(poly, 1)]
    result[0] = -sum(coefficient * (-1)**k for k, coefficient in enumerate(result))
    return result


def inner_product(poly, other):
    return sum(F(2, i + j + 1) * x * y for i, x in enumerate(poly)
               for j, y in enumerate(other) if (i + j) % 2 == 0)


def multiply(a, b):
    return [[sum(x * y for x, y in zip(row, column, strict=True))
             for column in zip(*b, strict=True)] for row in a]


def power(matrix, order):
    result = matrix
    for _ in range(order - 1):
        result = multiply(result, matrix)
    return result


class CompressionDefectTests(unittest.TestCase):
    def test_exact_finite_comparison(self):
        width = F(3, 2)
        order = 4
        for first in (8, 9):
            degrees = list(range(first - 2 * (order - 1), first + 4 * order - 2, 2))
            polys = {n: legendre(n) for n in degrees}
            primitives = {
                n: [-(width**2) * x for x in integrate_from_left(integrate_from_left(polys[n]))]
                for n in degrees
            }
            matrix = [[inner_product(polys[m], primitives[n]) * F(2 * m + 1, 2)
                       for n in degrees] for m in degrees]
            shift = order - 1
            self.assertEqual(degrees[shift], first)
            full = power(matrix, order)
            projected = power([row[shift:] for row in matrix[shift:]], order)
            diff = [[full[i + shift][j + shift] - projected[i][j]
                     for j in range(len(projected))] for i in range(len(projected))]
            self.assertEqual([row[:shift] for row in diff[:shift]], defect_block(width, first, order))
            self.assertTrue(all(x == 0 for row in diff[shift:] for x in row))
            self.assertTrue(all(x == 0 for row in diff for x in row[shift:]))

    def test_clamped_primitive(self):
        order = 4
        for first in (8, 9):
            derivative = legendre(first)
            for _ in range(2 * order):
                derivative = integrate_from_left(derivative)
                self.assertEqual(sum(derivative), 0)
                self.assertEqual(sum(x * (-1)**k for k, x in enumerate(derivative)), 0)
            self.assertEqual(derivative[-1], legendre(first)[-1] *
                             F(factorial(first), factorial(first + 2 * order)))

    def test_square_positive_and_cube_indefinite(self):
        width = F(11, 7)
        for first in (2100, 2101):
            eigenvalue = square_eigenvalue(width, first)
            self.assertGreater(eigenvalue, 0)
            self.assertLess(eigenvalue, square_eigenvalue(width, first - 2))
            self.assertLess(eigenvalue, bounded_norm(width, first, 2))
            matrix = defect_block(width, first, 3)
            self.assertEqual(matrix[1][1], 0)
            self.assertLess(-matrix[0][1] * matrix[1][0], 0)
            self.assertEqual(verify_order(width, first, 2)["sign"], "positive_semidefinite")
            self.assertEqual(verify_order(width, first, 3)["sign"], "indefinite")

    def test_rejects_unclamped_powers(self):
        with self.assertRaisesRegex(ArithmeticError, "clamped power range"):
            defect_block(F(1), 8, 5)
        with self.assertRaisesRegex(ArithmeticError, "clamped double primitives"):
            square_eigenvalue(F(1), 3)


if __name__ == "__main__":
    unittest.main()
