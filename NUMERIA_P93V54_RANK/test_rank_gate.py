import unittest
from flint import arb,arb_mat,ctx
from .rank_gate import rank_gate
class RankGateTests(unittest.TestCase):
    def test_positive(self):
        with ctx.workprec(256):
            h=arb_mat([[2,1],[1,2]]);c=arb_mat([[1],[1]])
            self.assertEqual(rank_gate(h,c,arb(1))['status'],'certified')
    def test_negative_not_certified(self):
        with ctx.workprec(256):
            h=arb_mat([[2,1],[1,2]]);c=arb_mat([[1],[1]])
            self.assertNotEqual(rank_gate(h,c,arb(2))['status'],'certified')
    def test_tiny_positive(self):
        with ctx.workprec(512):
            t=arb(2)**-240
            h=arb_mat([[t,0],[0,1]]);c=arb_mat([[t],[0]])
            self.assertEqual(rank_gate(h,c,arb(1))['status'],'certified')
    def test_uncertain_base(self):
        with ctx.workprec(256):
            h=arb_mat([[arb(0,1),0],[0,1]]);c=arb_mat([[1],[0]])
            self.assertNotEqual(rank_gate(h,c,arb(1))['status'],'certified')
if __name__=='__main__':unittest.main()
