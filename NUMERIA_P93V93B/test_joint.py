import unittest
from fractions import Fraction as F
from flint import arb,arb_mat,ctx
from .joint import split_panels,gate,RANK
from NUMERIA_P93V85.prime23 import BANDS
class Tests(unittest.TestCase):
    def test_panels(self):
        rows=split_panels()
        for i,(l,r) in enumerate(zip(BANDS[:-1],BANDS[1:])):
            self.assertEqual(sum(b-a for a,b,j in rows if j==i),r-l)
    def test_positive(self):
        with ctx.workprec(256):
            H=arb_mat(RANK+1,RANK+1)
            for i in range(RANK+1):H[i,i]=2
            H[0,1]=H[1,0]=1
            self.assertTrue(gate(H,1,1)['certified'])
    def test_negative(self):
        with ctx.workprec(256):
            H=arb_mat(RANK+1,RANK+1)
            for i in range(RANK+1):H[i,i]=1
            H[0,1]=H[1,0]=2
            self.assertFalse(gate(H,1,1)['certified'])
if __name__=='__main__':unittest.main()
