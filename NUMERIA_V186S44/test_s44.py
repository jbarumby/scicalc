from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from flint import arb,arb_mat,ctx
from NUMERIA_V186S41.angular import loewner
from NUMERIA_V186S43.structural import arch_moments,components as old_components
from NUMERIA_V186S44.angular import directional
from NUMERIA_V186S44.checkpoint import pack,unpack
from NUMERIA_V186S44.four_bands import split_floors
from NUMERIA_V186S44.moments import components,moments


class S44Tests(unittest.TestCase):
    def test_reference_moments(self):
        with ctx.workprec(256):
            width=F(8,5)
            old=arch_moments(width,16,ctx.prec)
            new,_=moments(width,16)
            self.assertTrue(all(a.overlaps(b) and b.rad()<arb((1,-200))
                                for a,b in zip(old,new,strict=True)))

    def test_pole_contour_rejected(self):
        with self.assertRaises(ArithmeticError):
            moments(F(5,2),5)

    def test_normalization_and_signed_contact(self):
        with ctx.workprec(384):
            width=F(8,5)
            shifts=[(arb(5)/8,arb(1)/3),(arb(9)/8,-arb(1)/5)]
            for p in (0,1):
                degrees=list(range(p,12,2))
                old=old_components(width,degrees,p,shifts,arch_moments(width,22,ctx.prec))
                reflected,_=moments(width,22,reflected=True)
                new=components(width,degrees,p,shifts,reflected)
                self.assertTrue(all(x.overlaps(y) for A,B in zip(old,new,strict=True)
                                     for x,y in zip(A.entries(),B.entries(),strict=True)))

    def test_angular_gram_against_historical_route(self):
        with ctx.workprec(512):
            for p in (0,1):
                degrees=list(range(p,16,2))
                _,ref,_=loewner(degrees,400+p,rank=10)
                new=directional(degrees,400+p,10)
                self.assertTrue(all(x.overlaps(y) for x,y in zip(new.entries(),ref.entries(),strict=True)))

    def test_directed_checkpoint_with_pin_and_tamper_control(self):
        with TemporaryDirectory() as root, ctx.workprec(256):
            target=Path(root)/"test.json.gz"
            config={"head_modes_max":2,"parity":1}
            x=arb(1)/3
            matrix=arb_mat([[arb(2),x],[x,arb(3)]])
            pin=pack(target,config,{"H":matrix},{"witness":"fixture"})
            restored,meta,pin_after=unpack(target,config,("H",),pin)
            self.assertEqual((pin_after,meta),(pin,{"witness":"fixture"}))
            self.assertTrue(all(a.contains(b) for a,b in zip(restored["H"].entries(),matrix.entries())))
            with self.assertRaises(ArithmeticError):
                unpack(target,config,("H",),"a"*64)
            target.write_bytes(target.read_bytes()+b"unexpected")
            with self.assertRaises(ArithmeticError):
                unpack(target,config,("H",),pin)

    def test_four_band_formula(self):
        with ctx.workprec(256):
            floors=split_floors(arb(1),[arb(1),arb(2),arb(3)],[arb(0)]*3,arb(1)/8)
            self.assertEqual(floors,[arb(n)/8 for n in (5,14,23,32)])
            with self.assertRaises(ArithmeticError):
                split_floors(arb(1),[arb(2),arb(1)],[arb(0)]*2,arb(1)/8)
