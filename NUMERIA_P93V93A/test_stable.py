import unittest
from flint import arb,ctx
from .stable import stable_bounds,setup,ORIGINAL_ERROR
from fractions import Fraction as F
import NUMERIA_P93V88.gram as G
class Tests(unittest.TestCase):
    def test_zero(self):
        x,y=stable_bounds(arb(2),arb(0),arb(0))
        self.assertTrue(x.is_zero() and y.is_zero())
    def test_positive(self):
        with ctx.workprec(256):
            d=arb(2);h=arb(1)/1000;e=arb(1)/100
            x,y=stable_bounds(d,h,e)
            self.assertGreater(x,h)
            self.assertGreater(y,h)
    def test_source_order(self):
        a,l,m=F(1568,1000),F(9,8),F(5)
        for n in (40,64):
            setup(n)
            self.assertEqual(G.interpolation_error(a,l,m,0),ORIGINAL_ERROR(a,l,m,0,n))
if __name__=='__main__':unittest.main()
