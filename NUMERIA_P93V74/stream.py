"""Strict independent streaming structure audit for V71 two-head checkpoints.

The expected context and payload digest must come from authenticated evidence.
This does not restore Arb balls or certify positivity.
"""
import gzip, hashlib, json, re
from pathlib import Path

SCHEMA='NUMERIA.P93V55.ARB_CHECKPOINT.1'
LABELS=('head_even','head_odd')
CUT=3230
HEX=re.compile(r'[0-9a-f]{64}\Z')

def require(ok,msg):
    if not ok:raise ValueError(msg)

def enc(obj):
    return json.dumps(obj,sort_keys=True,separators=(',',':'),ensure_ascii=True,allow_nan=False).encode('ascii')+b'\n'

def read_line(f,limit):
    raw=f.readline(limit+1)
    require(len(raw)<=limit and raw.endswith(b'\n'),'truncated or oversized record')
    return raw

def audit(path,expected_context,expected_sha,expected_bytes):
    path=Path(path);ctx=expected_context
    require(type(ctx) is dict and set(ctx)=={'plan_sha256','modes','bits','width_exact','table_sha256','cut'},'expected context fields')
    n=ctx['modes']
    require(type(n) is int and 0<n<=CUT and ctx['cut']==CUT and ctx['bits'] in (512,768,1024),'prefix and cut')
    require(all(isinstance(x,str) and HEX.fullmatch(x) for x in (expected_sha,ctx['plan_sha256'],ctx['table_sha256'])),'external hashes')
    require(path.stat().st_size==expected_bytes,'compressed byte count')
    header=enc({'schema':SCHEMA,'context':ctx,'matrices':[[k,n,n,True] for k in LABELS]})
    payload=hashlib.sha256();full=hashlib.sha256()
    count=0;size=0;rows={}
    with gzip.open(path,'rb') as f:
        raw=read_line(f,65536)
        require(raw==header,'header/context mismatch')
        payload.update(raw);full.update(raw);size+=len(raw)
        for name in LABELS:
            for i in range(n):
                raw=read_line(f,4*1024*1024)
                payload.update(raw);full.update(raw);size+=len(raw)
                row=json.loads(raw)
                require(type(row) is list and len(row)==3 and row[0]==name and type(row[1]) is int and row[1]==i and type(row[2]) is list and len(row[2])==i+1,'row label/order/shape')
                for t in row[2]:
                    require(type(t) is list and len(t)==4 and all(type(x) is int for x in t) and t[2]>=0,'invalid dyadic enclosure tuple')
                    count+=1
            rows[name]=n
        actual=payload.hexdigest()
        require(actual==expected_sha,'payload differs from external digest')
        tail=read_line(f,65536)
        require(tail==enc({'sha256':actual}),'missing or incorrect trailer')
        full.update(tail);size+=len(tail)
        require(f.read(1)==b'','trailing bytes')
    require(count==n*(n+1),'triangular entry count')
    return {'schema':'NUMERIA.P93V74.STREAM_AUDIT.1','checkpoint_schema':SCHEMA,
            'status':'structural_integrity_pass','context':ctx,'payload_sha256':actual,
            'full_decompressed_sha256':full.hexdigest(),'compressed_bytes':expected_bytes,
            'decompressed_bytes':size,'rows':rows,'triangular_entries':count,
            'mathematical_claims_verified':[],'crossing_certified':False}
