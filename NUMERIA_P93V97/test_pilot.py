import unittest
from flint import arb,arb_mat,ctx
from .pilot import Incremental,join,segment,SHARDS,M,OLD,RANK,PREFIXES
class Tests(unittest.TestCase):
    def test_partition(self):
        rows=[segment(range(36990),i) for i in range(SHARDS)]
        self.assertEqual(rows[0][0],0);self.assertEqual(rows[-1][1],36990)
        self.assertTrue(all(a[1]==b[0] for a,b in zip(rows,rows[1:])))
    def test_cross_and_new(self):
        with ctx.workprec(256):
            acc=Incremental(2,1)
            for p in (0,1):
                acc.add(p,[arb(1),arb(2)],[arb(3)],arb(2))
                acc.add(p,[arb(4),arb(5)],[arb(6)],arb(1))
            C,D=acc.finish()
            for p in (0,1):
                self.assertEqual(C[p],arb_mat([[30],[42]]))
                self.assertEqual(D[p],arb_mat([[54]]))
    def test_join(self):
        A=arb_mat([[1,2],[2,3]])
        C=arb_mat([[4],[5]]);D=arb_mat([[6]])
        self.assertEqual(join(A,C,D,old=1,rank=1),arb_mat([[1,4,2],[4,6,5],[2,5,3]]))
    def test_fixed_localization_limit(self):
        self.assertEqual((M,OLD,RANK),(600,400,12))
        self.assertEqual(PREFIXES,(400,450,500,550,600))
