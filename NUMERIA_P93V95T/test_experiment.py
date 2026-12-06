import unittest
from flint import arb,arb_mat,ctx
from .experiment import fwht,pauli_coeff,reconstruct,round_dyadic,gate
class Tests(unittest.TestCase):
    def test_walsh(self):
        a=[1,-2,3,7,4,0,-1,8]
        self.assertEqual(fwht(fwht(a)),[8*x for x in a])
    def test_real_pauli_roundtrip(self):
        A=[[i*7-j*3 for j in range(8)] for i in range(8)]
        self.assertEqual(reconstruct(pauli_coeff(A)),[[8*x for x in row] for row in A])
    def test_xz_sign(self):
        self.assertEqual(pauli_coeff([[0,-1],[1,0]]),[[0,0],[0,2]])
    def test_quantize(self):
        self.assertEqual(round_dyadic(arb((3,-2)),1),2)
        self.assertEqual(round_dyadic(arb((-3,-2)),1),-1)
    def test_gate(self):
        with ctx.workprec(256):
            I=arb_mat([[1,0],[0,1]])
            self.assertTrue(gate(I,I,True)['certified'])
            self.assertTrue(gate(I,I,True)['pauli_l1_gate_certified'])
            self.assertFalse(gate(arb_mat([[1,0],[0,-1]]),I)['certified'])
            self.assertFalse(gate(I,arb_mat([[1,0],[0,0]]))['certified'])
