import unittest

from flint import arb, arb_mat, ctx

from v113 import apply_transformed_head, certify_residual_from_products


class V113ResidualTests(unittest.TestCase):
    def test_certified_residual_bound(self):
        with ctx.workprec(768):
            T = arb_mat([[4, 0], [0, 5]])
            C = arb_mat([[1], [2]])
            D = arb_mat([[2]])
            Y = arb_mat([[arb(1) / 2], [0]])
            TY = T * Y
            result = certify_residual_from_products(TY, C, D, Y, arb(4))
            self.assertEqual(result["status"], "certified")
            self.assertTrue(result["residual_floor"] > 0)
            # Exact Schur is 19/20; the rigorous residual bound is 3/4.
            self.assertTrue(result["residual"][0, 0].overlaps(arb(3) / 4))
            self.assertTrue((arb(19) / 20) >= result["residual"][0, 0].upper())

    def test_associated_transformed_head_product(self):
        with ctx.workprec(768):
            R = arb_mat([[1, 0], [0, 1]])
            H = arb_mat([[4, 0], [0, 5]])
            Y = arb_mat([[arb(1) / 2], [0]])
            self.assertEqual(apply_transformed_head(R, H, Y), H * Y)

    def test_inconclusive_if_residual_not_positive(self):
        with ctx.workprec(768):
            TY = arb_mat([[0]])
            C = arb_mat([[3]])
            D = arb_mat([[1]])
            Y = arb_mat([[0]])
            result = certify_residual_from_products(TY, C, D, Y, arb(4))
            self.assertEqual(result["status"], "inconclusive_residual")

    def test_requires_fixed_exact_dyadic_Y(self):
        with ctx.workprec(768):
            TY = arb_mat([[0]])
            C = arb_mat([[1]])
            D = arb_mat([[2]])
            Y = arb_mat([[arb(1) / 3]])
            with self.assertRaises(ValueError):
                certify_residual_from_products(TY, C, D, Y, arb(4))


if __name__ == "__main__":
    unittest.main()
