import unittest
from flint import arb,arb_mat,ctx
from .experiment import compose,point_chain,stored_chain,restore,coupling_factors
from NUMERIA_P93V95T2.experiment import interval_gate
class Tests(unittest.TestCase):
    def test_shear_product(self):
        s=[{'R':arb_mat([[2]]),'X':arb_mat([[3]]),'factors':None},
           {'R':arb_mat([[5]]),'X':None,'factors':None}]
        self.assertEqual(compose(s),arb_mat([[2,-30],[0,5]]))
        self.assertEqual(compose(restore(stored_chain(s))),compose(s))
    def test_factorized_shear(self):
        s=[{'R':arb_mat([[2]]),'X':arb_mat([[0,0]]),'factors':(arb_mat([[3]]),arb_mat([[4,5]]))},
           {'R':arb_mat([[1,0],[0,1]]),'X':None,'factors':None}]
        self.assertEqual(compose(s),arb_mat([[2,-24,-30],[0,1,0],[0,0,1]]))
        self.assertEqual(compose(restore(stored_chain(s))),compose(s))
    def test_point_chain_gate(self):
        with ctx.workprec(256):
            H=arb_mat([[4,1,1],[1,4,1],[1,1,4]])
            s=point_chain(H,1,first=1)
            self.assertTrue(interval_gate(H,compose(s))['certified'])
    def test_rank_one(self):
        with ctx.workprec(256):
            X=arb_mat([[1,2,3],[2,4,6]])
            L,V=coupling_factors(X,1)
            self.assertTrue(all(abs(a-b)<arb((1,-200)) for a,b in zip(X.entries(),(L*V).entries())))
    def test_negative(self):
        self.assertIsNone(point_chain(arb_mat([[1,2],[2,1]]),1,first=1))
