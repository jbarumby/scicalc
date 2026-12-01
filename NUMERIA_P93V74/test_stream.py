import gzip,hashlib,tempfile,unittest
from pathlib import Path
from .stream import audit,enc,LABELS,SCHEMA

class StreamTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.p=Path(self.temp.name)/'head.gz'
        self.ctx={'plan_sha256':'a'*64,'modes':2,'bits':512,'width_exact':'1/2','table_sha256':'b'*64,'cut':3230}
    def tearDown(self):self.temp.cleanup()
    def make(self,mode='valid'):
        h=enc({'schema':SCHEMA,'context':self.ctx,'matrices':[[k,2,2,True] for k in LABELS]})
        r=[enc([k,i,[[1,0,0,0]]*(i+1)]) for k in LABELS for i in range(2)]
        if mode=='radius':r[0]=enc([LABELS[0],0,[[1,0,-1,0]]])
        if mode=='bool':r[0]=enc([LABELS[0],0,[[True,0,0,0]]])
        if mode=='shape':r[1]=enc([LABELS[0],1,[[1,0,0,0]]])
        if mode=='order':r[1],r[2]=r[2],r[1]
        data=h+b''.join(r);d=hashlib.sha256(data).hexdigest()
        trailer=enc({'sha256':d})
        if mode=='missing':trailer=b''
        if mode=='trailer':trailer=enc({'sha256':'0'*64})
        if mode=='trailing':trailer+=b'\n'
        gz=gzip.compress(data+trailer,mtime=0)
        if mode=='crc':gz=gz[:-8]+bytes([gz[-8]^1])+gz[-7:]
        self.p.write_bytes(gz)
        return ('0'*64 if mode=='digest' else d),len(gz)
    def test_valid_prefix(self):
        d,s=self.make();r=audit(self.p,self.ctx,d,s)
        self.assertEqual(r['triangular_entries'],6);self.assertFalse(r['crossing_certified'])
    def test_bad_fixtures(self):
        for mode in ('radius','bool','shape','order','missing','trailer','trailing','crc','digest'):
            with self.subTest(mode=mode):
                d,s=self.make(mode)
                with self.assertRaises((ValueError,OSError,EOFError)):audit(self.p,self.ctx,d,s)
    def test_wrong_external_context(self):
        d,s=self.make()
        with self.assertRaises(ValueError):audit(self.p,{**self.ctx,'width_exact':'2/3'},d,s)
    def test_wrong_size(self):
        d,s=self.make()
        with self.assertRaises(ValueError):audit(self.p,self.ctx,d,s+1)
if __name__=='__main__':unittest.main()
