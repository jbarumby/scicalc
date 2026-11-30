import unittest
from .final_crossing import header
class FinalGateTests(unittest.TestCase):
    def test_partial(self):
        r={'schema':'NUMERIA.P93V61.HEAD.1','cut':3230,'bits':512,'head_at_cut_certified':False,'stages':[{'modes':800,'certified':True}]}
        with self.assertRaises(ArithmeticError):header(r)
    def test_missing_parity(self):
        r={'schema':'NUMERIA.P93V61.HEAD.1','cut':3230,'bits':512,'head_at_cut_certified':True,'stages':[{'modes':3230,'certified':True,'sectors':[{'parity':0,'status':'certified','dimension':3230}]}]}
        with self.assertRaises(ArithmeticError):header(r)
    def test_valid_header_not_certificate(self):
        r={'schema':'NUMERIA.P93V61.HEAD.1','cut':3230,'bits':512,'head_at_cut_certified':True,'stages':[{'modes':3230,'certified':True,'sectors':[{'parity':p,'status':'certified','dimension':3230} for p in (0,1)]}]}
        self.assertEqual(header(r)[0],512)
if __name__=='__main__':unittest.main()
