"""Directed controls for the recursive Schur and exact quadrature."""
from fractions import Fraction as F
import unittest

from flint import arb,arb_mat,ctx
from NUMERIA_V186S37.weighted_probes import full_spatial_gram

from NUMERIA_V186S43.block_schur import blocks_positive,certified_floor
from NUMERIA_V186S43.physical import congruence_floor,diagnose_failure
from NUMERIA_V186S43.structural import arch_moments,components,gauss_nodes,spatial_gram
from NUMERIA_V186S42.progression import head


class PhysicalTest(unittest.TestCase):
    def test_shifted_floor_is_not_an_ldl_pivot(self):
        M=arb_mat([[100,99],[99,100]])
        with ctx.workprec(256):
            self.assertIsNone(blocks_positive(M,arb(1),chunk=1))
            self.assertIsNotNone(blocks_positive(M,arb(1)/2,chunk=1))
            self.assertEqual(certified_floor(M)[0],arb(1)/2)

    def test_positive_diagonal_does_not_certify_bad_schur(self):
        M=arb_mat([[4,3],[3,1]])
        with ctx.workprec(256):
            self.assertIsNone(blocks_positive(M,arb(0),chunk=1))

    def test_dyadic_congruence_yields_shift_of_original_matrix(self):
        H=arb_mat([[100,99],[99,100]])
        with ctx.workprec(256):
            floor,witness=congruence_floor(H)
            self.assertTrue(0<floor<arb(1))
            self.assertEqual(witness["method"],"dyadic_Gershgorin_congruence")
            self.assertIsNotNone(blocks_positive(H,floor))
            self.assertIsNone(congruence_floor(arb_mat([[4,3],[3,1]])))

    def test_failure_witness_is_for_the_minorant(self):
        H=arb_mat([[4,0],[0,4]])
        G=arb_mat([[1,0],[0,5]])
        with ctx.workprec(256):
            claim=diagnose_failure(H,G,1)
            self.assertEqual(claim["first_unresolved_prefix_at_zero_shift"],2)
            self.assertEqual(claim["cause"],"negative_direction_of_minorant")
            self.assertGreater(int(claim["rayleigh"]["physical_head"]["lo"][0]),0)
            self.assertLess(int(claim["rayleigh"]["Schur_minorant"]["hi"][0]),0)

    def test_large_interval_cannot_certify_zero_second_pivot(self):
        b=arb("1 +/- 0.01")
        with ctx.workprec(256):
            self.assertIsNone(blocks_positive(arb_mat([[1,b],[b,1]]),arb(0),chunk=1))

    def test_three_band_loewner_gain_preserves_off_diagonal(self):
        with ctx.workprec(256):
            row=arb_mat([[1,-2,3]])
            G=row.transpose()*row
            gain=G*(arb(1)/2-arb(1)/4)
            self.assertTrue(gain[0,0]>0)
            self.assertTrue(gain[0,1]<0)
            self.assertTrue((row*gain*row.transpose())[0,0]>0)
            z=arb_mat([[2],[1],[0]])
            self.assertTrue((z.transpose()*gain*z)[0,0].is_zero())

    def test_gauss_rule_has_exact_degree(self):
        with ctx.workprec(256):
            nodes=gauss_nodes(7,ctx.prec)
            for j in range(14):
                exact=arb(0) if j%2 else arb(2)/(j+1)
                self.assertTrue(sum((w*x**j for x,w in nodes),arb(0)).overlaps(exact))

    def test_signed_spatial_gram_against_antiderivative(self):
        with ctx.workprec(256):
            shifts=[(arb(1)/3,arb(3)/5),(arb(4)/5,-arb(2)/7)]
            for modes in ([0,2,4],[1,3,5]):
                new,info=spatial_gram(shifts,modes)
                old=full_spatial_gram(shifts,modes)
                self.assertEqual(info["exact_Gauss_Legendre_order"],modes[-1]+1)
                self.assertTrue(all(a.overlaps(b) for a,b in zip(new.entries(),old.entries(),strict=True)))

    def test_common_archimedean_moments_against_separate_integrals(self):
        with ctx.workprec(256):
            width=F(8,5)
            shifts=[(arb(5)/8,arb(1)/3),(arb(9)/8,arb(1)/5)]
            common=arch_moments(width,10,ctx.prec)
            for p in (0,1):
                modes=list(range(p,p+6,2))
                A,P,B=components(width,modes,p,shifts,common)
                old=head(width,modes,p,shifts)
                self.assertTrue(all(a.overlaps(b) for a,b in zip((A-P+B).entries(),old.entries(),strict=True)))


if __name__=="__main__":
    unittest.main()
