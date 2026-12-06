import unittest
from fractions import Fraction as F
from flint import arb,ctx
from .pilot import tight_boundary,segment,SHARDS
from .nodes import node_offsets,weights_exact,NODES
from NUMERIA_P93V89 import low_couplings as K
class Tests(unittest.TestCase):
    def test_segments(self):
        cells=range(36990)
        chunks=[segment(cells,i) for i in range(SHARDS)]
        self.assertEqual(chunks[0][0],0)
        self.assertEqual(chunks[-1][1],len(cells))
        self.assertTrue(all(a[1]==b[0] for a,b in zip(chunks,chunks[1:])))
    def test_boundary(self):
        with ctx.workprec(768):
            for t in (arb(250),arb(300),arb(500),arb(779),arb(781)):
                old=K.boundary_bessels(arb(1),t);new=tight_boundary(arb(1),t)
                self.assertTrue(all(x.overlaps(y) for x,y in zip(old,new)))
            self.assertLess(tight_boundary(arb(1),arb(779))[0].rad(),K.boundary_bessels(arb(1),arb(779))[0].rad())
    def test_nodes(self):
        xs=node_offsets(F(9,8))
        self.assertEqual(len(set(xs)),NODES)
        self.assertTrue(all(abs(x)<F(9,16) for x in xs))
    def test_signed_weights(self):
        xs=[F(-3,4),F(-1,4),F(1,4),F(3,4)]
        ms=[F(2,k+1) if k%2==0 else F(0) for k in range(7)]
        for j in range(4):
            self.assertEqual(sum(weights_exact(xs,ms,j)),ms[j])
