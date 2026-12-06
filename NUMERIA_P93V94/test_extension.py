import unittest
from fractions import Fraction as F
from .nodes import node_offsets,weights_exact,NODES,configure
from NUMERIA_P93V91 import joint as J
from NUMERIA_P93V89 import ordinary as O,exceptional as X
from NUMERIA_P93V93B.test_joint import Tests as Prior
class Tests(unittest.TestCase):
    def test_nodes(self):
        xs=node_offsets(F(9,8))
        self.assertEqual(len(xs),NODES)
        self.assertEqual(len(set(xs)),NODES)
        self.assertTrue(all(abs(x)<F(9,16) for x in xs))
    def test_exact_signed_weights(self):
        xs=[F(-3,4),F(-1,4),F(1,4),F(3,4)]
        ms=[F(2,k+1) if k%2==0 else F(0) for k in range(7)]
        for j in range(4):
            w=weights_exact(xs,ms,j)
            for k in range(4):
                self.assertEqual(sum(a*t**k for a,t in zip(w,xs)),ms[k+j])
    def test_config(self):
        configure()
        self.assertEqual(J.ORDER,24)
        self.assertEqual(O.NODES,NODES)
        self.assertEqual(X.NODES,NODES)
