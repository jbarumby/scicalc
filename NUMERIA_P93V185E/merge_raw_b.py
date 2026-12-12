"""Rebuild the V182 five-panel raw B artifact from per-panel Arb checkpoints.
No R regeneration and no archive match claimed. Exact outward addition of dyadic
endpoints rather than midpoint arithmetic.
"""
import argparse,gzip,json,hashlib
from fractions import Fraction as F
from pathlib import Path
from NUMERIA_P93V185B import recompute_increment as parent

def req(ok,msg):
    if not ok: raise ArithmeticError(msg)
def dy(x): return int(x[0])*F(2)**int(x[1])
def encode(x):
    den=x.denominator
    req(den&(den-1)==0,'not dyadic')
    return [str(x.numerator),-(den.bit_length()-1)]
def add(a,b):
    req(len(a)==len(b)==612 and all(len(x)==50 for x in a+b),'shape')
    return [[[encode(dy(x[0])+dy(y[0])),encode(dy(x[1])+dy(y[1]))] for x,y in zip(u,v,strict=True)] for u,v in zip(a,b,strict=True)]
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('directory',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
    combined=None; provenance=[]
    for i in range(110,115):
        f=a.directory/('panel-%03d.json.gz'%i);raw=f.read_bytes();h=hashlib.sha256(raw).hexdigest()
        req(h==(a.directory/('panel-%03d.sha256'%i)).read_text().strip(),'checkpoint pin')
        d=parent.parse(gzip.decompress(raw));c=d['context']
        req(c['panel']==i and c['bits']==768 and c['node_indices']==list(range(144)) and c['gram_sha256']==parent.GRAM_SHA and d['full_panel'],'panel context')
        req(c['backend'] in ('historical','cylindrical') and (not provenance or c['backend']==provenance[0]['backend']),'same backend')
        req(len(d['B'])==2,'parities')
        for mat in d['B']:
            req(len(mat)==612 and all(len(row)==50 for row in mat),'B shape')
            req(all(dy(x[0])<=dy(x[1]) for row in mat for x in row),'ordered intervals')
        combined=d['B'] if combined is None else [add(x,y) for x,y in zip(combined,d['B'],strict=True)]
        provenance.append({'panel':i,'sha256':h,'backend':c['backend']})
    out={'schema':'NUMERIA.P93V185B.INDEPENDENT_RAW_B_INCREMENT.1','archived_increment_sha256':parent.INCREMENT_SHA,
         'parities':combined,'panel_indices':list(range(110,115)),'source_gram_sha256':parent.GRAM_SHA,
         'scope':'raw B before applying original R, archived comparison pending','checkpoint_sources':provenance}
    a.output.write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0))
if __name__=='__main__':main()
