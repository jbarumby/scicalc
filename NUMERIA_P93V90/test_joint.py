import unittest
from fractions import Fraction as F
from flint import arb,arb_mat,ctx
from .joint import join,block,gate,gl_error
class Tests(unittest.TestCase):
    def test_join(self):
        A=arb_mat(2,2,[2,0,0,2]);B=arb_mat(1,1,[1]);C=arb_mat(2,1,[1,0])
        H=join(A,C,B)
        self.assertEqual(block(H,0,2,2,3),C)
        self.assertEqual(block(H,2,3,0,2),C.transpose())
    def test_positive_schur(self):
        with ctx.workprec(256):
            r=gate(arb_mat(2,2,[2,0,0,2]),arb_mat(1,1,[1]),arb_mat(2,1,[1,0]))
            self.assertEqual(r['status'],'certified')
    def test_inconclusive_schur(self):
        with ctx.workprec(256):
            r=gate(arb_mat(1,1,[1]),arb_mat(1,1,[1]),arb_mat(1,1,[2]))
            self.assertEqual(r['status'],'inconclusive_schur')
    def test_gl_error(self):
        with ctx.workprec(256):
            a=arb(157)/100
            self.assertGreater(gl_error(a,F(100),8),0)
            self.assertLess(gl_error(a,F(100),8),gl_error(a,F(100),3))
if __name__=='__main__':unittest.main()
