"""V186-R: authenticated triangular metric bound, no global promotion."""
import gzip
import hashlib
import json
import sys
from fractions import Fraction as F
from pathlib import Path

PIN = 'b41e9bb20100581d139b8205abb033bb32545bc7cd29e5ac6df976aee6ff10ed'
SCHEMA = 'NUMERIA.P93V112.V108_REUSABLE_CONGRUENCE.1'

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def dyadic(pair):
    a, e = map(int, pair)
    return F(a) * F(2) ** e

def up(x, bits=256):
    require(x >= 0 and bits >= 0, 'invalid rounding input')
    y = x * (1 << bits)
    return F(-(-y.numerator // y.denominator), 1 << bits)

def bounds(rows):
    n = len(rows)
    require(n > 0 and all(len(row) == n-i for i,row in enumerate(rows)), 'shape')
    require(all(row[0] != 0 for row in rows), 'singular triangular factor')
    b = [F(0)] * n
    c = [F(0)] * n
    for i in range(n-1,-1,-1):
        b[i] = up((1 + sum(abs(rows[i][j-i])*b[j] for j in range(i+1,n))) / abs(rows[i][0]))
    for i in range(n):
        c[i] = up((1 + sum(abs(rows[j][i-j])*c[j] for j in range(i))) / abs(rows[i][0]))
    B,C = max(b),max(c)
    return B,C,1/(B*C)

def certify(path):
    raw = Path(path).read_bytes()
    require(len(raw) == 41993306 and hashlib.sha256(raw).hexdigest() == PIN, 'V108 size/SHA mismatch')
    data = json.loads(gzip.decompress(raw))
    require(data['schema'] == SCHEMA and data['precision_bits'] == 768, 'schema/precision')
    require([p['parity'] for p in data['parities']] == [0,1], 'parities')
    out = []
    for p in data['parities']:
        n = p['dimension']
        vals = p['R_upper_triangular_exact_dyadic']
        require(n == 612 and len(vals) == n*(n+1)//2, 'dimension/entry count')
        k=0; rows=[]
        for i in range(n):
            rows.append([dyadic(x) for x in vals[k:k+n-i]])
            k += n-i
        B,C,g = bounds(rows)
        out.append(dict(parity=p['parity'],inverse_inf_upper=str(B),inverse_one_upper=str(C),RstarR_lower=str(g)))
    return dict(factor_sha256=PIN,metric_factor_certified=True,parities=out,head650_release=False,crossing_certified=False,RH_certified=False)

def selftest():
    require(bounds([[F(2)]]) == (F(1,2),F(1,2),F(4)), 'scalar')
    require(bounds([[F(2),F(3)],[F(1)]]) == (F(2),F(5,2),F(1,5)), 'triangular')
    require(up(F(1,3)) >= F(1,3), 'rounding direction')
    require(up(F(1,3))-F(1,3) < F(1,2**256), 'rounding width')
    try: bounds([[F(0)]])
    except ValueError: pass
    else: raise ValueError('singular accepted')
    try: bounds([[F(1),F(2)]])
    except ValueError: pass
    else: raise ValueError('shape accepted')
    try: certify(__file__)
    except ValueError: pass
    else: raise ValueError('untrusted bytes accepted')
    print('7/7 self-tests passed; original V108 not tested')

if __name__ == '__main__':
    if len(sys.argv) == 2 and sys.argv[1] == '--selftest': selftest()
    elif len(sys.argv) == 2: print(json.dumps(certify(sys.argv[1]),indent=2))
    else: raise SystemExit('usage: verify_metric.py --selftest | v108-reusable-congruence.json.gz')
