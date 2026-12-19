from fractions import Fraction as F
import unittest

from flint import acb, arb, ctx
from NUMERIA_V186S31.certify import ball
from .high_arch import expansion, corrected_norm


class HighArch(unittest.TestCase):
    def test_exact_coefficients(self):
        coeff,const=expansion(12)
        self.assertEqual(coeff[:2],(-F(1,24),-F(7,960)))
        self.assertEqual(len(coeff),12)
        self.assertGreater(const,0)

    def test_direct_digamma_at_fixed_frequencies(self):
        with ctx.workprec(512):
            for k in (1,4,12):
                coeff,const=expansion(k)
                for t in (1,2,5,1000,8192):
                    freq=arb(t)
                    exact=acb(arb(1)/4,freq/2).digamma().real-(freq/2).log()
                    poly=sum((ball(c)/freq**(2*j) for j,c in enumerate(coeff,1)),arb(0))
                    self.assertTrue((exact-poly).abs_upper() < ball(const)/freq**(2*k+2))

    def test_tail_bound_both_parities(self):
        with ctx.workprec(512):
            for p in (0,1):
                self.assertLess(corrected_norm(F(1568,1000),p,12),arb("2e-60"))
