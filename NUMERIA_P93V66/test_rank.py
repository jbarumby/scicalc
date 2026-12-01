import unittest
from fractions import Fraction as F
from flint import arb,arb_mat,ctx
from NUMERIA_P93V55_ADAPTIVE.gate import gate
from .pilot import panel_index,panel_error
class RankTests(unittest.TestCase):
    def test_panel_alignment(self):
        self.assertEqual(panel_index(4480,4496),343)
        self.assertEqual(panel_index(4496,4500),344)
        self.assertEqual(panel_error(4480,4496),4*panel_error(4496,4500))
    def test_explicit_two_panels(self):
        with ctx.workprec(256):
            H=arb_mat([[4,0],[0,4]])
            C1=arb_mat([[1],[0]]);C2=arb_mat([[0],[1]])
            C=arb_mat([[1,0],[0,1]])
            self.assertEqual(H-C1*C1.transpose()-C2*C2.transpose(),H-C*C.transpose())
            self.assertEqual(gate(H,C,arb(1))['status'],'certified')
            self.assertEqual(gate(H-C*C.transpose(),arb_mat(2,0),arb(1))['status'],'certified')
if __name__=='__main__':unittest.main()
