import unittest
from flint import arb,arb_mat,ctx
from .experiment import schur,split,interval_gate
class Tests(unittest.TestCase):
    def test_exact_identity(self):
        with ctx.workprec(256):
            G=arb_mat([[2,0],[0,2]]);B=arb_mat([[1],[2]]);D=arb_mat([[5]])
            for X in (arb_mat([[0],[0]]),arb_mat([[1],[3]]),arb_mat([[arb(1)/2],[1]])):
                S,E=schur(D,G,B,arb(2),X)
                self.assertTrue(S[0,0].contains(arb(5)/2))
    def test_conservative_residual(self):
        G=arb_mat([[2]]);B=arb_mat([[1]]);D=arb_mat([[2]]);X=arb_mat([[0]])
        S,E=schur(D,G,B,arb(1),X)
        self.assertTrue(S[0,0]<arb(3)/2)
    def test_rank_one_coupling(self):
        with ctx.workprec(256):
            H=arb_mat([[4,0,1,1,1],[0,4,1,1,1],[1,1,4,0,0],[1,1,0,4,0],[1,1,0,0,4]])
            r,s=split(H,2)
            self.assertIsNotNone(r)
            self.assertEqual(s['selected_rank'],1)
            self.assertTrue(s['selected_slots']<s['dense_slots'])
    def test_indefinite(self):
        H=arb_mat([[1,2],[2,1]])
        r,s=split(H,1)
        self.assertIsNone(r)
