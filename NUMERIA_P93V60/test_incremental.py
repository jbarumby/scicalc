"""Small independent rectangular/symmetric and checkpoint regressions."""
import tempfile,unittest
from pathlib import Path
from fractions import Fraction as F
from flint import arb,arb_mat,ctx
from NUMERIA_P93V55_ADAPTIVE.checkpoint import save_checkpoint,load_checkpoint,CheckpointError
from .model import spectral,gram
from .progress import certify
WIDTH=F(14166065,10**7)
class IncrementalTests(unittest.TestCase):
    def test_columns(self):
        with ctx.workprec(512):
            a,_=spectral(8,WIDTH,0,slice(0,2));b,_=spectral(8,WIDTH,3,slice(0,2))
            for p in (0,1):
                for i in range(8):
                    for j in range(3,8):self.assertTrue(a[p][i,j].overlaps(b[p][i,j-3]))
    def test_gram(self):
        with ctx.workprec(512):
            ep=[(F(1),F(-1)),(F(2),F(1))]
            a=gram(ep,8,WIDTH);b=gram(ep,8,WIDTH,3)
            for p in (0,1):
                for j in range(3,8):
                    for i in range(j+1):self.assertTrue(a[p][i,j].overlaps(b[p][i,j-3]))
    def test_shift_and_checkpoint(self):
        with ctx.workprec(512), tempfile.TemporaryDirectory() as d:
            a=arb_mat([[2,1],[1,2]]);b=arb_mat([[2,1,0],[1,2,0],[0,0,3]])
            rows=certify((a,a));self.assertTrue(all(x['status']=='certified' for x in rows))
            result=certify((b,b),rows);self.assertTrue(all(x['status']=='certified' for x in result))
            path=Path(d)/'c.gz';c={'plan_sha256':'a'*64}
            sha=save_checkpoint(path,{'head':b},context=c,symmetric=('head',))
            m,_=load_checkpoint(path,context=c,shapes={'head':(3,3)},symmetric=('head',),expected_sha256=sha)
            self.assertTrue(all(m['head'][i,j].contains(b[i,j]) for i in range(3) for j in range(3)))
            with self.assertRaises(CheckpointError):
                load_checkpoint(path,context=c,shapes={'head':(3,3)},symmetric=('head',),expected_sha256='b'*64)
if __name__=='__main__':unittest.main()
