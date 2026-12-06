import unittest
from flint import arb,arb_mat,ctx
from .experiment import geometry,apply,streamed
from NUMERIA_P93V95T4.experiment import compose
class Tests(unittest.TestCase):
    def chain(self):
        return [{'R':arb_mat([[2]]),'X':arb_mat([[0,0]]),'factors':(arb_mat([[1]]),arb_mat([[3,4]]))},
                {'R':arb_mat([[1,2],[0,1]]),'X':None,'factors':None}]
    def test_factor_application(self):
        with ctx.workprec(256):
            stages=self.chain();n,layout=geometry(stages);R=compose(stages);A=arb_mat([[1,2],[3,4],[5,6]])
            self.assertEqual(apply(A,layout),R*A)
            self.assertEqual(apply(A,layout,True),R.transpose()*A)
    def test_dense_shear(self):
        stages=self.chain();stages[0]['X']=arb_mat([[3,4]]);stages[0]['factors']=None
        _,layout=geometry(stages)
        A=arb_mat([[1],[2],[3]])
        self.assertEqual(apply(A,layout),compose(stages)*A)
    def test_streamed_identity(self):
        with ctx.workprec(256):
            stages=self.chain();R=compose(stages);V=R.inv();H=V.transpose()*V
            ref=R.transpose()*(H*R)
            for b in (1,2,3):self.assertTrue(streamed(H,stages,b,ref)['certified'])
    def test_reject_negative(self):
        stages=[{'R':arb_mat([[1,0],[0,1]]),'X':None,'factors':None}]
        self.assertFalse(streamed(arb_mat([[1,0],[0,-1]]),stages,1)['certified'])
