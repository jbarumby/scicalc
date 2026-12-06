import unittest
from flint import arb,arb_mat,ctx
from .experiment import flatten,unflatten,tt,contract,cross,interval_gate
class Tests(unittest.TestCase):
    def test_index(self):
        A=arb_mat([[i*4+j for j in range(4)] for i in range(4)])
        self.assertEqual(unflatten(flatten(A,2),2),A)
    def test_rank_one_identity(self):
        with ctx.workprec(256):
            A=arb_mat([[int(i==j) for j in range(8)] for i in range(8)])
            cores=tt(A,3,1,arb(0))
            B=unflatten(contract(cores),3)
            self.assertTrue(all(x.overlaps(y) for x,y in zip(A.entries(),B.entries())))
            self.assertTrue(interval_gate(A,B)['certified'])
    def test_full_rank_reconstruction(self):
        with ctx.workprec(256):
            A=arb_mat([[i*i+j*3+int(i==j) for j in range(8)] for i in range(8)])
            cores=tt(A,3,4,arb((1,-200)))
            B=unflatten(contract(cores),3)
            self.assertTrue(all(abs(x-y)<arb((1,-180)) for x,y in zip(A.entries(),B.entries())))
    def test_gate_indefinite(self):
        I=arb_mat([[1,0],[0,1]])
        self.assertFalse(interval_gate(arb_mat([[1,0],[0,-1]]),I)['certified'])
    def test_gate_singular(self):
        self.assertFalse(interval_gate(arb_mat([[1,0],[0,1]]),arb_mat([[1,0],[0,0]]))['certified'])
