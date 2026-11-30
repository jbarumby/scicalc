import unittest
from fractions import Fraction as F
from flint import ctx
from .model import spectral
from .debit import derive
from .chords import EDGES

class ChordTests(unittest.TestCase):
    def test_derived_debit(self):
        data={'table_sha256':'x','spectral_certificate':{'status':'certified'},
              'record':{'bands':[{'left':4250,'right':4500,'coefficient_upper':'361/100'}]},
              'cross_endpoints':[['4250','-361/100'],['4500','361/100']]}
        panels=[{'left':l,'right':r,'lower':'1','upper':'3','linear':'0' if l==4250 else '4','constant':'9' if l==4250 else '-3'} for l,r in zip(EDGES,EDGES[1:])]
        proof={'table_sha256':'x','panels':panels,'max_ratio':'9/361'}
        debit=derive(data,proof)
        self.assertEqual(debit['last_band_multiplier'],'1/100')
        self.assertEqual(debit['signed_linear_by_panel']['4256'],'1/25')
        self.assertEqual(F(debit['extra_GL120_entry_error_exact']),F(16*244*10**41,3*4**240*25))
    def test_weighted_spectral(self):
        with ctx.workprec(512):
            w=F(14166065,10**7)
            a,_=spectral(8,w,0,slice(329,330))
            b,_=spectral(8,w,3,slice(329,330),{'4256':'1/4'})
            for p in (0,1):
                for i in range(8):
                    for j in range(3,8):
                        self.assertTrue((a[p][i,j]*3/4).overlaps(b[p][i,j-3]))
if __name__=='__main__':unittest.main()
