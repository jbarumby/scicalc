import json, unittest
from fractions import Fraction as F
from math import factorial
from .scalar import encode, decode

class ScalarTests(unittest.TestCase):
    def test_prime17_exact(self):
        mu=F(509999999999,10**12); eps=F(1,10**207)
        data=encode(eps,3230,mu)
        self.assertLess(len(json.dumps(data)),1000)
        self.assertEqual(decode(json.loads(json.dumps(data)),cut=3230,mu=mu),eps+9*F(48,factorial(6460))**2/mu)
    def test_mutations(self):
        data=encode('1/100',3230,'1/2')
        for key,value in [('pole_numerator',20735),('factorial_argument',6459),('factorial_power',1),('tail_floor','1/3')]:
            with self.subTest(key=key), self.assertRaises(ValueError):
                decode({**data,key:value},cut=3230,mu=F(1,2))
    def test_reject_invalid(self):
        for eps,cut,mu in [(-1,3230,1),(1,0,1),(1,3230,0)]:
            with self.assertRaises(ValueError):encode(eps,cut,mu)
if __name__=='__main__':unittest.main()
