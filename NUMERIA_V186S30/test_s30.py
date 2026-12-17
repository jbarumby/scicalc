"""Exact regression and adversarial tests for the S30 bridge."""
import unittest,sys,tempfile,json
from fractions import Fraction as F
from pathlib import Path
from assemble_real import S,ij,join,same_prefix,pin,h
ROOT=Path(__file__).resolve().parent
# Use a bundled replay subset when available, otherwise original input directory.
sys.path.insert(0,str(ROOT/'replay_inputs'/'NUMERIA_V186S26'))
sys.path.insert(0,str(ROOT.parent/'inputs'/'NUMERIA_V186S26'))
from two_level import reduce,row_floor,validW,validK
class Bridge(unittest.TestCase):
    def test_signed_rounding(self):
        self.assertEqual(ij([['-3',-770],['-1',-770]]),(-1,0))
        self.assertEqual(ij([['1',-770],['3',-770]]),(0,1))
    def test_cross_retained(self):
        self.assertEqual(join([[(1,2)]],[[(3,4)]],[[(5,6)]]),[[(1,2),(3,4)],[(3,4),(5,6)]])
        self.assertFalse(same_prefix([[(1,2)]],[[(3,4)]]))
    def test_exact_schur(self):
        K=[[(2*S,2*S),(S,S)],[(S,S),(2*S,2*S)]]
        R,g=reduce(K,[[1<<40]])
        self.assertEqual(R,[[(3*S//2,3*S//2)]])
        self.assertEqual(g,2*S*(1<<80))
        self.assertGreater(row_floor(R,[[1<<40]]),0)
    def test_reject_bad_data(self):
        with tempfile.TemporaryDirectory() as d:
            f=Path(d)/'a';f.write_bytes(b'original');ha=h(b'original')
            self.assertEqual(pin(f,ha),b'original')
            f.write_bytes(b'altered')
            with self.assertRaises((ArithmeticError,ValueError)):pin(f,ha)
        with self.assertRaises(ArithmeticError):validW([[0]],1)
        with self.assertRaises(ArithmeticError):validK([[(2,1)]])
        with self.assertRaises(ArithmeticError):validK([[(1,1),(2,2)],[(3,3),(4,4)]])
    def test_head_revalidated(self):
        # An old witness must not be accepted on a nonpositive current head.
        with self.assertRaises(ArithmeticError):reduce([[(-S,-S),(0,0)],[(0,0),(S,S)]],[[1<<40]])
if __name__=='__main__':unittest.main()
