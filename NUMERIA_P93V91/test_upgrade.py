import unittest
from fractions import Fraction as F
from flint import arb,ctx
from NUMERIA_P93V90.test_joint import Tests as Historical
from NUMERIA_P93V88.gram import interpolation_error
from .upgrade import configure,NODES,BITS
import NUMERIA_P93V88.gram as G
import NUMERIA_P93V89.ordinary as O
from .joint import gl_error
class Upgrade(unittest.TestCase):
    def test_precision_configuration(self):
        configure()
        self.assertEqual(G.NODES,NODES)
        self.assertEqual(G.BITS,BITS)
        self.assertEqual(O.NODES,NODES)
        self.assertGreater(O.ORDER,24)
        self.assertEqual(G.interpolation_error(F(1568,1000),F(9,8),F(5),0),interpolation_error(F(1568,1000),F(9,8),F(5),0,NODES))
    def test_interpolation_gain(self):
        a=F(1568,1000);l=F(9,8);m=F(5)
        self.assertLess(interpolation_error(a,l,m,0,64),interpolation_error(a,l,m,0,40)/10**30)
    def test_quadrature_gain(self):
        with ctx.workprec(BITS):
            a=arb(1568)/1000
            self.assertLess(gl_error(a,F(100),12),gl_error(a,F(100),8)/10**18)
