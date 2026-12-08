#!/usr/bin/env python3
"""Cache the verified congruence baseline once for future low-rank proposals."""
import gzip, json
from pathlib import Path
import os, sys
from flint import arb, arb_mat, ctx
V97_ROOT=Path(os.environ.get('NUMERIA_V97_ROOT','/tmp/scicalc-v97'))
sys.path.insert(0,str(V97_ROOT))
from NUMERIA_P93V40.interval_ldl import dyadic
from NUMERIA_P93V95A.nodes import BITS
from NUMERIA_P93V97 import pilot as V97
from NUMERIA_P93V93B import joint as J

FINAL = Path(os.environ.get('NUMERIA_V97_FINAL','/tmp/NUMERIA_P93V97_final'))
CERT = Path(os.environ.get('NUMERIA_V112_FACTOR_OUT','/tmp/NUMERIA_P93V112_ADAPTATIVA/v108-reusable-congruence.json.gz'))

def endpoint(pair):
    return arb((int(pair[0]), int(pair[1])))

def interval(bounds):
    lo, hi = (endpoint(x) for x in bounds)
    if not lo <= hi:
        raise ValueError('reversed dyadic interval')
    return arb(((lo+hi)/2).mid(), ((hi-lo)/2).upper())

def exact(pair):
    return endpoint(pair)

def main():
    cert=json.loads(gzip.decompress(CERT.read_bytes()))
    joint=V97.load(FINAL/'joint.json.gz')
    if cert['source_joint_sha256'] != __import__('hashlib').sha256((FINAL/'joint.json.gz').read_bytes()).hexdigest():
        raise ValueError('source binding mismatch')
    with ctx.workprec(BITS):
        for p in (0,1):
            head=J.unpack(joint['parities'][p]['head_lower_intervals'])
            row=cert['parities'][p]
            n=row['dimension']
            pairs=row['R_upper_triangular_exact_dyadic']
            if len(pairs)!=n*(n+1)//2: raise ValueError('compact factor length mismatch')
            values=[]; k=0
            for i in range(n):
                for j in range(n):
                    if i<=j:
                        values.append(exact(pairs[k]));k+=1
                    else:
                        values.append(arb(0))
            R=arb_mat(n,n,values)
            transformed=R.transpose()*(head*R)
            if not all(x.is_finite() for x in transformed.entries()):
                raise ArithmeticError('nonfinite transformed baseline')
            row_bounds=[]
            for i in range(n):
                diag=transformed[i,i].lower()
                for j in range(n):
                    if i==j: continue
                    sym=transformed[i,j].intersection(transformed[j,i])
                    if not sym.is_finite(): raise ArithmeticError('nonfinite symmetric intersection')
                    diag-=abs(sym).upper()
                row_bounds.append(diag)
            gamma=min(row_bounds)
            if not gamma>0: raise ArithmeticError(f'baseline dominance lost in parity {p}')
            gamma_lower=gamma.lower()
            if not gamma_lower>0: raise ArithmeticError(f'baseline lower endpoint lost in parity {p}')
            row['baseline_transformed_intervals']=[[
                [dyadic(transformed[i,j].lower()),dyadic(transformed[i,j].upper())]
                for j in range(n)] for i in range(n)]
            row['baseline_transformed_gershgorin_floor_lower_dyadic']=dyadic(gamma_lower)
            print(json.dumps({'parity':p,'dimension':n,'baseline_positive':True,
                              'gamma_lower_dyadic':dyadic(gamma_lower)},sort_keys=True),flush=True)
    tmp=CERT.with_suffix('.tmp')
    tmp.write_bytes(gzip.compress(json.dumps(cert,separators=(',',':')).encode(),mtime=0))
    tmp.replace(CERT)
    import hashlib
    print('artifact',CERT,'sha256',hashlib.sha256(CERT.read_bytes()).hexdigest(),flush=True)

if __name__=='__main__': main()
