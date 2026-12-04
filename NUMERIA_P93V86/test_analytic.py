import tempfile,unittest
from pathlib import Path
from fractions import Fraction as F
from flint import ctx
from .replay import rows,cells,SUB
from .directional import trace_caps
from NUMERIA_P93V81.localization import CellMeanKernel
class Tests(unittest.TestCase):
    def test_cover(self):
        with tempfile.TemporaryDirectory() as root:
            p=Path(root)/'t.csv';p.write_text('left16,right16,deficit_micro\n72002,72003,123\n72015,72016,456\n')
            v=list(cells(p,4500,4502))
            self.assertEqual((v[0][0],v[-1][1]),(72000*SUB,72032*SUB))
            self.assertTrue(all(a[1]==b[0] for a,b in zip(v,v[1:])))
            self.assertEqual([d for l,r,d in v if d],[123,456])
    def test_bad_cell(self):
        with tempfile.TemporaryDirectory() as root:
            p=Path(root)/'t.csv';p.write_text('left16,right16,deficit_micro\n72002,72003,123\n72002,72003,456\n')
            with self.assertRaises(ArithmeticError):list(rows(p,4500,4502))
    def test_rank_and_trace(self):
        with ctx.workprec(192):
            r=trace_caps([84258,84259],[F(1,4),F(1,4)],CellMeanKernel(F(1568,1000)))
            for v in r.values():
                self.assertGreater(v['rayleigh_lower'],0)
                self.assertGreaterEqual(v['rank_one_residual_upper'],0)
                self.assertGreater(v['cell_means_residual_upper'],0)
                self.assertLess(v['rank_one_residual_upper'],v['trace_upper'])
if __name__=='__main__':unittest.main()
