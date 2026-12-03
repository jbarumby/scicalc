"""Independent checks of the fresh eleven-term quadrature budget."""

from fractions import Fraction as F
from unittest import TestCase

from flint import acb, arb, ctx

from NUMERIA_P93V40.spectral_replay import NineTermSymbol
from NUMERIA_P93V79_POST_CLOSURE.next_nineteen import feasibility

from .quadrature import (
    ORDER, PANELS, T, ElevenTermSymbol, ball, entry_remainder, panel_entry_remainder,
    quadrature_budget,
)


class QuadratureTests(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.width = F(feasibility()["trial_half_width_exact"])

    def test_archimedean_extension_matches_real_symbol(self):
        with ctx.workprec(192):
            old = NineTermSymbol()
            fresh = ElevenTermSymbol()
            for t in (arb(0), arb(19), arb(4499)):
                with self.subTest(t=t):
                    extended = fresh(acb(t))
                    a16 = arb(2).log() / 2
                    a17 = 2 * arb(17).log() / arb(17).sqrt()
                    independent = old.point_margin(t, 0) - a16 * (arb(16).log() * t).cos()
                    independent -= a17 * (arb(17).log() * t).cos()
                    self.assertTrue(extended.imag.contains(0))
                    self.assertTrue(extended.real.overlaps(independent))
                    self.assertTrue(fresh(t).overlaps(independent))
            z = acb(arb(25), arb(9))
            self.assertTrue(fresh(z).overlaps(fresh(-z)))
            self.assertTrue(fresh(z).conjugate().overlaps(fresh(z.conjugate())))

    def test_directed_budget_covers_the_complete_schedule(self):
        budget = quadrature_budget(self.width, 3450)
        self.assertEqual(len(PANELS), 345)
        self.assertEqual(PANELS[0][0], 0)
        self.assertEqual(PANELS[-1][1], T)
        self.assertEqual([row["panel_count"] for row in budget["panel_families"]], [64, 281])
        self.assertEqual(budget["quadrature_order"], 120)
        entry = F(16, 3 * 4**240) * (16 * 100 + (4500 - 16) * 10**39)
        self.assertEqual(entry_remainder(), entry)
        self.assertEqual(sum(panel_entry_remainder(*row) for row in PANELS), entry)
        self.assertEqual(F(budget["entry_error_upper_exact"]), entry)
        self.assertEqual(F(budget["operator_norm_error_upper_exact"]), 3450 * entry)
        self.assertLess(F(budget["operator_norm_error_upper_exact"]), F("3e-98"))
        with self.assertRaises(ArithmeticError):
            quadrature_budget("1.474")
        with self.assertRaises(ValueError):
            panel_entry_remainder(0, 1)

    def test_first_constant_legendre_entry_against_direct_integration(self):
        left, right = PANELS[0]
        with ctx.workprec(640):
            width, middle, radius = ball(self.width), ball((left + right) / 2), ball((right - left) / 2)
            symbol = ElevenTermSymbol()
            scale = 2 * width / arb.pi()

            def integrand(z, analytic):
                return scale * (width * z).sinc()**2 * symbol(z)

            def gauss_term(index):
                node, weight = arb.legendre_p_root(ORDER, index, weight=True)
                return weight * integrand(middle + radius * node, False)

            quadrature = radius * sum((gauss_term(index) for index in range(ORDER)), arb(0))
            tolerance = arb(2)**-535
            direct = acb.integral(integrand, acb(ball(left)), acb(ball(right)),
                                  abs_tol=tolerance, rel_tol=tolerance)
            self.assertTrue(direct.imag.contains(0))
            self.assertLess(abs(direct.real - quadrature), ball(panel_entry_remainder(left, right)))
