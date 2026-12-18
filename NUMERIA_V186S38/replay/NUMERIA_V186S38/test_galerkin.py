"""Independent checks for the exact-polynomial tail trial."""
import json
from pathlib import Path
import unittest

from flint import arb, ctx

from .galerkin import build
from NUMERIA_V186S31.certify import inputs


class GalerkinTest(unittest.TestCase):
    def test_baseline_overlap_and_trial(self):
        root=Path(__import__("os").environ.get("S37_ROOT","/tmp/s37_root"))
        known=json.loads((root/"NUMERIA_V186S37/evidence/PHYSICAL_PROBES.json").read_bytes())
        with ctx.workprec(384):
            width,_=inputs(root/"NUMERIA_V186S32/sources/v97-prepared.zip")
            for parity in (0,1):
                c,t,x,r,order,bits,modes=build(width,parity,4,4)
                self.assertGreater(order,max(modes))
                self.assertLess(bits,8192)
                for row in known["parities"][str(parity)]["T_probes"]:
                    bounds=row["physical_Weil"]
                    lo,hi=(bounds[key]["dyadic"] for key in ("lower","upper"))
                    before=arb((int(lo[0]),lo[1])).union(arb((int(hi[0]),hi[1])))
                    current=t[modes.index(row["m"]),modes.index(row["n"])]+arb(0,r)
                    self.assertTrue(current.overlaps(before))
                self.assertTrue(any(not v.is_zero() for v in x.entries()))
                self.assertTrue(all(v.is_exact() for v in x.entries()))
                self.assertTrue(all(v.abs_upper() < arb((1,-48)) for v in (c-t*x).entries()))


if __name__=="__main__":
    unittest.main()
