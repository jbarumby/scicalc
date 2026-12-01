import unittest
from fractions import Fraction as F
from flint import ctx
from NUMERIA_P93V65.model import spectral
from .final_crossing import header
from .model import CUT

class Tests(unittest.TestCase):
    def test_partial_rejected(self):
        with self.assertRaises(ArithmeticError):
            header({'schema':'NUMERIA.P93V71.HEAD.1','cut':CUT,'bits':512,'head_at_cut_certified':False,'stages':[{'modes':800,'certified':True}]})
    def test_missing_parity_rejected(self):
        with self.assertRaises(ArithmeticError):
            header({'schema':'NUMERIA.P93V71.HEAD.1','cut':CUT,'bits':512,'head_at_cut_certified':True,'stages':[{'modes':CUT,'certified':True,'sectors':[{'parity':0,'status':'certified','dimension':CUT,'rank':0}]}]})
    def test_transfer_sign(self):
        with ctx.workprec(512):
            a,c=spectral(6,F(14166065,10**7),panel_slice=slice(329,330))
            b,d=spectral(6,F(14166065,10**7),panel_slice=slice(329,330),linears={'4256':'3/4'})
            self.assertEqual((c,d),(1,1))
            for p in (0,1):
                for i in range(6):
                    for j in range(6):self.assertTrue((a[p][i,j]/4).overlaps(b[p][i,j]))
if __name__=='__main__':unittest.main()
