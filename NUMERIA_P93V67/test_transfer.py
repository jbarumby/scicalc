"""Regression for weighted difference quadrature at an aligned panel."""
import unittest
from fractions import Fraction as F
from flint import ctx
from NUMERIA_P93V65.model import spectral

class TransferTests(unittest.TestCase):
    def test_difference_sign(self):
        with ctx.workprec(512):
            width=F(14166065,10**7)
            a,count=spectral(8,width,panel_slice=slice(329,330))
            b,count2=spectral(8,width,panel_slice=slice(329,330),linears={'4256':'5/4'})
            self.assertEqual((count,count2),(1,1))
            for p in (0,1):
                for i in range(8):
                    for j in range(8):
                        self.assertTrue((-a[p][i,j]/4).overlaps(b[p][i,j]))
    def test_panel_partition(self):
        self.assertEqual(16+16*(329-64),4256)
        self.assertEqual(16+16*(344-64),4496)
        self.assertEqual(len(range(4256,4500,16)),16)
if __name__=='__main__':unittest.main()
