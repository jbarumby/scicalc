import unittest
from fractions import Fraction as F
from directional import constants,extension,log,A_HI,K,HMAX,BRIDGE,MU

def width():return (log(17)[1]/2+A_HI)/2
class Tests(unittest.TestCase):
    def test_constants(self):
        r=constants();self.assertEqual(r['scalar_loss'],230000028);self.assertGreater(r['scalar_improvement_display'],10**13);self.assertFalse(r['crossing_certified'])
    def test_tiny_floor(self):
        r=extension(width(),F(1,10**80));h=F(r['ratio_increment']);self.assertEqual(h,BRIDGE*F(1,10**80)/(2*K));self.assertFalse(r['crossing_certified'])
    def test_cap(self):self.assertEqual(F(extension(width(),1)['ratio_increment']),HMAX)
    def test_zero(self):
        with self.assertRaises(ArithmeticError):extension(width(),0)
    def test_wrong_width(self):
        with self.assertRaises(ArithmeticError):extension(F(1386,1000),1)
if __name__=='__main__':unittest.main()
