import unittest
from flint import arb,arb_mat,ctx
from .transport import transport,RANK
from NUMERIA_P93V88.gram import identity,gram_floor
class Tests(unittest.TestCase):
    def test_embedding(self):
        with ctx.workprec(256):
            G=identity(RANK);L,_,_=gram_floor(G)
            B=arb_mat(2,RANK);B[0,0]=arb((1,-1));B[1,1]=arb((1,-2))
            H,C,floor,Z,E=transport(G,L,B)
            self.assertTrue(floor>0)
            self.assertTrue(all(x.contains(0) for x in E.entries()))
            self.assertTrue(H[0,0].contains(arb((3,-2))))
    def test_reject_singular(self):
        G=identity(RANK);L,_,_=gram_floor(G)
        B=arb_mat(1,RANK);B[0,0]=1
        with self.assertRaises(ArithmeticError):transport(G,L,B)
