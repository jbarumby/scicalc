import unittest
from fractions import Fraction as F
from flint import arb,ctx,arb_mat
from .gram import moments,interpolation_weights,interpolation_error,sample_kernel,gram_floor
class Tests(unittest.TestCase):
    def test_moments(self):
        ms=moments([(0,1000000),(1,1000000)],F(1,1024),5)
        self.assertEqual(ms[0],F(2,1024));self.assertEqual(ms[1],0)
        self.assertEqual(ms[2],F(2,3*1024**3))
    def test_signed_polynomial(self):
        ms=moments([(0,1000000),(1,1000000)],F(1,1024),4)
        nodes=[-F(1,1024),F(0),F(1,1024)]
        w=interpolation_weights(nodes,ms,1)
        self.assertEqual(sum(w),0)
        self.assertEqual(sum(x*y for x,y in zip(nodes,w)),ms[2])
    def test_error(self):
        self.assertGreater(interpolation_error(F(1568,1000),F(9,8),F(5),0),0)
        self.assertLess(interpolation_error(F(1568,1000),F(9,8),F(5),0),F(1,10**30))
    def test_gram(self):
        with ctx.workprec(192):
            a=arb(3)/2
            for p in (0,1):
                g=arb_mat(2,2,[sample_kernel(a,t,u,p) for t in (F(5),F(6)) for u in (F(5),F(6))])
                _,floor,_=gram_floor(g)
                self.assertGreater(floor,0)
if __name__=='__main__':unittest.main()
