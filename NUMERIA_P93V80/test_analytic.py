import unittest,tempfile
from pathlib import Path
from fractions import Fraction as F
from .replay import rows,cells,SUB
from .localize import kernel,candidate,S,PI,A

class Tests(unittest.TestCase):
    def setUp(self):
        self.d=tempfile.TemporaryDirectory();self.p=Path(self.d.name)/'table.csv'
    def tearDown(self):self.d.cleanup()
    def write(self,s):self.p.write_text('left16,right16,deficit_micro\n'+s)
    def test_full_gap_cover(self):
        self.write('72002,72003,123\n72015,72016,456\n')
        v=list(cells(self.p,4500,4502))
        self.assertEqual(v[0][0],72000*SUB)
        self.assertEqual(v[-1][1],72032*SUB)
        self.assertTrue(all(a[1]==b[0] for a,b in zip(v,v[1:])))
        self.assertEqual([d for l,r,d in v if d],[123,456])
    def test_overlap(self):
        self.write('72002,72003,123\n72002,72003,456\n')
        with self.assertRaises(ArithmeticError):list(rows(self.p,4500,4502))
    def test_outside(self):
        self.write('71999,72000,123\n')
        with self.assertRaises(ArithmeticError):list(rows(self.p,4500,4502))
    def test_zero_cap(self):
        self.write('72000,72001,0\n')
        with self.assertRaises(ArithmeticError):list(rows(self.p,4500,4502))
    def test_exact_single_component(self):
        p=[[72000,72001,1000000]];b=kernel(p)
        r=candidate(p,b,2);m=r['mass_upper_units'][0]
        self.assertEqual(F(r['c_exact']),F(int(b(0,1)[0,0])*m, S*S)/PI)
        self.assertGreater(F(r['c_exact']),0)
if __name__=='__main__':unittest.main()
