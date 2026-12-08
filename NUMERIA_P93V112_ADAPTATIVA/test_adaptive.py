import unittest
from sympy import Matrix, diag, eye, zeros, Rational as Q
from adaptive import gain, propose, restricted_residual, pd
class Tests(unittest.TestCase):
    def setUp(self):
        self.g=diag(Q(1,2),Q(3,4),1,2)
        self.k=diag(1,1,1,1)
        self.h=diag(Q(1,100),Q(2,100),2,3)
    def test_nested(self):
        prev=zeros(4)
        for r in range(1,5):
            now=gain(self.g,self.k,eye(4)[:,:r],2)
            self.assertTrue((now-prev).is_positive_semidefinite)
            prev=now
    def test_target_exact(self):
        w=Matrix([1,2,0,0]); z=propose(self.g,self.k,w)
        full=gain(self.g,self.k,eye(4),2); sub=gain(self.g,self.k,z,2)
        self.assertEqual((full-sub)*w,zeros(4,1))
    def test_residual(self):
        z=Matrix([1,1,0,0]); w=eye(4)[:,:2]
        full=gain(self.g,self.k,eye(4),2); sub=gain(self.g,self.k,z,2)
        self.assertEqual(w.T*(full-sub)*w,restricted_residual(self.g,self.k,z,w,2))
    def test_threshold(self):
        z1=eye(4)[:,:1]; z2=eye(4)[:,:2]
        self.assertFalse(pd(self.h+gain(self.g,self.k,z1,2)-Q(1,2)*eye(4)))
        self.assertTrue(pd(self.h+gain(self.g,self.k,z2,2)-Q(1,2)*eye(4)))
    def test_duplicate(self):
        z=propose(self.g,self.k,eye(4)[:,:1]); self.assertEqual(propose(self.g,self.k,eye(4)[:,:1],z),z)
    def test_invalid(self):
        with self.assertRaises(ValueError): gain(diag(0,1),eye(2),eye(2),1)
        with self.assertRaises(ValueError): gain(eye(2),eye(2),Matrix([[1,1],[0,0]]),1)
        with self.assertRaises(ValueError): gain(eye(2),eye(2),eye(2),0)
    def test_woodbury_reduced_inertia(self):
        t=diag(2,3); v=eye(2); b=Matrix([[1]]); eta=Q(2)
        c=Matrix([[0,1],[1,-1]])/eta
        updated=t+v*c*v.T
        reduced=-c.inv()-v.T*t.inv()*v
        self.assertLess(reduced.det(),0)  # one positive and one negative pivot
        self.assertTrue(pd(updated))
        middle=c.inv()+v.T*t.inv()*v
        woodbury=t.inv()-t.inv()*v*middle.inv()*v.T*t.inv()
        self.assertEqual(woodbury,updated.inv())
if __name__=='__main__': unittest.main()
