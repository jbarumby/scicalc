from unittest import TestCase

from flint import arb_mat, ctx

from NUMERIA_P93V185B import checkpoints

from .alternate_replay import block_cholesky, freeze_factor, v97_heads
from .compare_archived_panel import group
from .geometry_replay import replay as replay_geometry
from .schur import positivity


class IndependentCoordinateTests(TestCase):
    def test_block_cholesky_and_new_exact_coordinate(self):
        with ctx.workprec(768):
            a = arb_mat([[4,2,0],[2,3,1],[0,1,2]])
            l,pivot = block_cholesky(a,2)
            self.assertGreater(pivot,0)
            self.assertTrue((l*l.transpose()).contains(a))
            r, rec, norm2 = freeze_factor(a)
            self.assertGreater(norm2,0)
            self.assertEqual(rec["dimension"],3)
            self.assertTrue(positivity(r.transpose()*(a*r),allow_ldl=False).certified)
            with self.assertRaisesRegex(ValueError,"pivot 1"):
                block_cholesky(arb_mat([[1,2],[2,1]]),1)

    def test_factor_and_historical_group_adversarial_source(self):
        with self.assertRaisesRegex(ValueError,"authentic original V97 archive"):
            v97_heads(b"changed")
        with self.assertRaisesRegex(ValueError,"original V97 preparation ZIP"):
            replay_geometry(b"changed")
        p = 167
        lo,hi,band = checkpoints.grid()[p]
        shape = {key:(1,1) for key in checkpoints.SHAPES}
        records = [{"parity":j,"C":[[["-1","1"]]],"D":[[["0","0"]]],
                    "C_width":f"1/{1 << 767}","D_width":"0"} for j in range(2)]
        doc = {"schema":checkpoints.GROUP_SCHEMA,"panel":p,"start":0,"stop":24,"band":band,
               "interval":[str(lo),str(hi)],"source_R_sha256":checkpoints.R_PIN,
               "head650_release":False,"parities":records}
        self.assertEqual(group(checkpoints.canonical_gzip(doc),p,0,shapes=shape)["0_C"],[[(-1,1)]])
        doc["band"] = band+1
        with self.assertRaisesRegex(ValueError,"factor context"):
            group(checkpoints.canonical_gzip(doc),p,0,shapes=shape)
