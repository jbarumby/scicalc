import tempfile,unittest,json,zipfile
from pathlib import Path
from .handoff import select,digest,unpack

class HandoffTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.root=Path(self.temp.name);self.e=self.root/'e';self.c=self.root/'c';self.e.mkdir();self.c.mkdir()
    def tearDown(self):self.temp.cleanup()
    def fixture(self,n=1250,failed=False):
        p=self.c/f'prime17-v71-head-{n}-p512.gz';p.write_bytes(b'mock; not an Arb checkpoint')
        context={'plan_sha256':'a'*64,'modes':n,'bits':512,'width_exact':'1/2','table_sha256':'b'*64,'cut':3230}
        cp={'file':p.name,'data_sha256':'c'*64,'gzip_bytes':p.stat().st_size,'context':context};p.with_suffix('.json').write_text(json.dumps(cp))
        stage={'modes':n,'certified':True,'sectors':[{'parity':i,'status':'certified','dimension':n,'rank':0,'whole_head_floor_lower_dyadic':['1',-250]} for i in (0,1)],'checkpoint':cp}
        self.stage=stage;self.rec={'schema':'NUMERIA.P93V71.HEAD.1','cut':3230,'bits':512,'plan_sha256':'a'*64,'stages':[stage]+([{'modes':1500,'certified':False}] if failed else []),'head_at_cut_certified':n==3230}
        self.plan={'schema':'NUMERIA.P93V71.PLAN.1','cut':3230,'width_exact':'1/2','table_sha256':'b'*64};self.write()
    def write(self):
        for name,obj in [('plan',self.plan),('progression',self.rec),(f"stage_{self.stage['modes']}",self.stage)]: (self.e/(name+'.json')).write_text(json.dumps(obj))
        (self.e/'SHA256SUMS').write_text(''.join(f'{digest(p)}  ./{p.name}\n' for p in sorted(self.e.glob('*.json'))))
    def test_extend(self):self.fixture();self.assertEqual(select(self.e,self.c,1750)['action'],'extend')
    def test_recover_after_failure(self):self.fixture(failed=True);self.assertEqual(select(self.e,self.c,1500)['modes'],1250)
    def test_reject_skip(self):
        self.fixture()
        with self.assertRaises(ValueError):select(self.e,self.c,3230)
    def test_reject_missing_parity(self):
        self.fixture();self.stage['sectors'].pop();self.write()
        with self.assertRaises(ValueError):select(self.e,self.c,1500)
    def test_reject_tampered_manifest(self):
        self.fixture();(self.e/'plan.json').write_text('{}')
        with self.assertRaises(ValueError):select(self.e,self.c,1500)
    def test_final_route_only_at_cut(self):
        self.fixture(3230);r=select(self.e,self.c,3230);self.assertEqual(r['action'],'final_crossing');self.assertFalse(r['crossing_certified'])
    def test_archive_digest_and_path(self):
        p=self.root/'z.zip'
        with zipfile.ZipFile(p,'w') as z:z.writestr('../outside','x')
        with self.assertRaises(ValueError):unpack(p,'0'*64,self.root/'bad')
        with self.assertRaises(ValueError):unpack(p,digest(p),self.root/'bad2')
if __name__=='__main__':unittest.main()
