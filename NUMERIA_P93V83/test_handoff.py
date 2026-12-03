import gzip,hashlib,json,tempfile,unittest
from pathlib import Path
from .stream import audit,enc
from .handoff import select
class Tests(unittest.TestCase):
    def setUp(self):
        self.d=tempfile.TemporaryDirectory();self.root=Path(self.d.name);self.e=self.root/'e';self.e.mkdir();self.c=self.root/'c';self.c.mkdir()
        self.n=1000;self.ctx={'plan_sha256':'a'*64,'modes':self.n,'bits':512,'width_exact':'1473/1000','cut':3450,'scheme':3}
        self.cp={'file':'prime19-v82-1000-p512.gz','data_sha256':'b'*64,'context':self.ctx,'gzip_bytes':3}
        (self.c/self.cp['file']).write_bytes(b'abc')
        (self.c/'prime19-v82-1000-p512.json').write_text(json.dumps(self.cp))
        self.s={'modes':1000,'certified':True,'checkpoint':self.cp,'sectors':[{'parity':p,'status':'certified','rank':0,'dimension':1000,'whole_head_floor_lower_dyadic':['1',-10]} for p in (0,1)]}
        self.a={'schema':'NUMERIA.P93V81.ANALYTIC.1','analytical_budgets_verified':True,'pilot_localization_scheme':3,'prime_19_crossing_certified':False,'coupling':{'cut_per_parity':3450,'tail_floor_lower_exact':'1/5','width_exact':'1473/1000'}}
        self.r={'schema':'NUMERIA.P93V82.HEAD.1','cut':3450,'bits':512,'crossing_certified':False,'head_at_cut_certified':False,'plan_sha256':'a'*64,'stages':[self.s]}
        self.write()
    def tearDown(self):self.d.cleanup()
    def write(self):
        for n,v in [('analytic.json',self.a),('progression.json',self.r),('stage_1000.json',self.s)]:(self.e/n).write_text(json.dumps(v))
        (self.e/'SHA256SUMS').write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.name+'\n' for p in sorted(self.e.glob('*.json'))))
    def test_valid(self):self.assertEqual(select(self.e,self.c,1000,1500)['modes'],1000)
    def test_bad_target(self):
        with self.assertRaises(ValueError):select(self.e,self.c,1000,1750)
    def test_failed_sector(self):
        self.s['sectors'][1]['status']='inconclusive';self.write()
        with self.assertRaises(ValueError):select(self.e,self.c,1000,1500)
    def test_wrong_sidecar(self):
        (self.c/'prime19-v82-1000-p512.json').write_text('{}')
        with self.assertRaises(ValueError):select(self.e,self.c,1000,1500)
    def test_stream(self):
        c=dict(self.ctx,modes=2)
        head=enc({'schema':'NUMERIA.P93V55.ARB_CHECKPOINT.1','context':c,'matrices':[[k,2,2,True] for k in ('head_even','head_odd')]})
        body=head+b''.join(enc([k,i,[[1,0,0,0]]*(i+1)]) for k in ('head_even','head_odd') for i in range(2))
        d=hashlib.sha256(body).hexdigest();p=self.root/'stream.gz'
        p.write_bytes(gzip.compress(body+enc({'sha256':d})))
        self.assertEqual(audit(p,c,d,p.stat().st_size)['triangular_entries'],6)
        p.write_bytes(gzip.compress(body+enc({'sha256':d})+b'x'))
        with self.assertRaises(ValueError):audit(p,c,d,p.stat().st_size)
if __name__=='__main__':unittest.main()
