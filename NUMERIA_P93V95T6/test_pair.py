import unittest
from flint import arb,arb_mat,ctx
from .experiment import pair_gate
from NUMERIA_P93V95T4.experiment import compose
class Tests(unittest.TestCase):
    def chain(self):
        return [{'R':arb_mat([[2]]),'X':arb_mat([[0,0]]),'factors':(arb_mat([[1]]),arb_mat([[3,4]]))},
                {'R':arb_mat([[1,2],[0,1]]),'X':None,'factors':None}]
    def test_exact_identity(self):
        with ctx.workprec(256):
            s=self.chain();R=compose(s);V=R.inv();H=V.transpose()*V
            ref=R.transpose()*(H*R)
            for b in (1,2,3):self.assertTrue(pair_gate(H,s,b,ref)['certified'])
    def test_residual_rows(self):
        H=arb_mat([[1,arb((1,-3)),arb((1,-2))],[arb((1,-3)),1,0],[arb((1,-2)),0,1]])
        s=[{'R':arb_mat([[1,0,0],[0,1,0],[0,0,1]]),'X':None,'factors':None}]
        for b in (1,2,3):
            p=pair_gate(H,s,b,H);m,e=p['residual_norm_upper_dyadic']
            self.assertEqual(arb((int(m),e)),arb((3,-3)))
    def test_indefinite(self):
        H=arb_mat([[1,2],[2,1]])
        s=[{'R':arb_mat([[1,0],[0,1]]),'X':None,'factors':None}]
        self.assertFalse(pair_gate(H,s,1)['certified'])
    def test_singular(self):
        s=[{'R':arb_mat([[1,0],[0,0]]),'X':None,'factors':None}]
        self.assertFalse(pair_gate(arb_mat([[1,0],[0,1]]),s,1)['certified'])
