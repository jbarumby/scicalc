import unittest
from fractions import Fraction as F
from stability import constants,extension,log,A_LO,A_HI,LOSS,BRIDGE,MU

def sample_width():
    # A rational strictly between log(17)/2 and the historical upper cap.
    return (log(17)[1]/2+A_HI)/2

class Tests(unittest.TestCase):
    def test_constants(self):
        self.assertGreater(constants()['retained_high_surplus_lower_display'],26)
        self.assertFalse(constants()['crossing_certified'])
    def test_extension(self):
        a=sample_width();r=extension(a,F(1,10**80));b=F(r['width_b']);m=BRIDGE*F(1,10**80)
        self.assertGreater(b,a);self.assertEqual(m-LOSS*(b/a-1),m/2);self.assertFalse(r['crossing_certified'])
    def test_reject_zero(self):
        with self.assertRaises(ArithmeticError):extension(sample_width(),0)
    def test_reject_old_width(self):
        with self.assertRaises(ArithmeticError):extension(F(1386,1000),1)
    def test_larger_assumed_floor(self):
        r=extension(sample_width(),1);self.assertEqual(F(r['minorant_floor_m']),BRIDGE*MU)
if __name__=='__main__':unittest.main()
