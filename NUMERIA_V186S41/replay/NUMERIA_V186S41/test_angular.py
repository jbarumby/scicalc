from fractions import Fraction as F
import unittest
from flint import arb, arb_mat, ctx

from .angular import ball, gauss_pair, loewner, moments
from NUMERIA_V186S37.extended_congruence import cholesky_diagonal


class AngularTests(unittest.TestCase):
    def test_sylvester_and_partial_gram_on_both_parities(self):
        with ctx.workprec(512):
            for p in (0,1):
                m=[p,p+2,p+4]
                n0=14+p
                scalar,anisotropic,_=loewner(m,n0,rank=5,eta=F(1,64),terms=64)
                G=arb_mat(3,3)
                for n in range(n0,n0+48,2):
                    w=arb(2*n+1).sqrt()
                    z=[]
                    for j in m:
                        a,b=n*(n+1),j*(j+1)
                        rhs=w*arb(2*j+1).sqrt()/a
                        x=w*arb(2*j+1).sqrt()/(a-b)
                        self.assertTrue((x-x*b/a-rhs).contains(0))
                        z.append(x)
                    z=arb_mat(3,1,z)
                    G+=z*z.transpose()
                self.assertIsNotNone(cholesky_diagonal(anisotropic-G,arb(0)))
                for j in range(3):
                    self.assertTrue((scalar[j,j]-anisotropic[j,j]).lower()>-arb("1e-130"))

    def test_finite_gram_retains_cross_terms(self):
        with ctx.workprec(256):
            modes=[0,2,4]
            degrees=[8,10,12,14]
            rank=3
            V=arb_mat(3,rank,[arb(2*m+1).sqrt()*arb(m*(m+1))**j
                              if j else arb(2*m+1).sqrt()
                              for m in modes for j in range(rank)])
            F=arb_mat(len(degrees),rank,[arb(2*n+1).sqrt()/arb(n*(n+1))**(j+1)
                                        for n in degrees for j in range(rank)])
            L=F*V.transpose()
            direct=L.transpose()*L
            gamma=F.transpose()*F
            reconstructed=V*gamma*V.transpose()
            for j in range(3):
                for k in range(3):
                    self.assertTrue(direct[j,k].overlaps(reconstructed[j,k]))
            diagonal=arb_mat(rank,rank,[gamma[j,j] if j==k else arb(0)
                                        for j in range(rank) for k in range(rank)])
            self.assertGreater(direct[1,1],(V*diagonal*V.transpose())[1,1])

    def test_exact_rational_discrete_moment_subsum_and_gauss(self):
        with ctx.workprec(512):
            a,_,scale=moments(20,4,128)
            b,_,_=moments(20,4,256,sharp=False)
            self.assertTrue(all(x.overlaps(y) for x,y in zip(a,b,strict=True)))
            self.assertEqual(gauss_pair(a)['moment_degree_exact_through'],3)
            for j,x in enumerate(a):
                s=sum((F((2*n+1)*scale**j,(n*(n+1))**(j+2)) for n in range(20,100,2)),F(0))
                self.assertGreater(x.lower(),ball(s))

    def test_reject_non_separated_or_mixed_parity(self):
        for modes,first in (([0,3],10),([12],10)):
            with self.assertRaises(ArithmeticError):
                loewner(modes,first)

    def test_entrywise_order_is_not_loewner_order(self):
        A=arb_mat([[1,0],[0,1]])
        B=arb_mat([[1,1],[1,1]])
        self.assertIsNone(cholesky_diagonal(B-A,arb(0)))
