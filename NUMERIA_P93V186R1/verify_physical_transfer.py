"""V186-R1: exact rational sufficient gate in pre-congruence coordinates.
Input is a hypothesis, not authentication of historical assembly.
All entries are closed intervals [lo,hi] of integer or rational strings.
"""
import json
import sys
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def q(x):
    need(type(x) in (str, int), 'exact rational required')
    return F(x)


def matrix(raw, n, m):
    need(n > 0 and m > 0 and len(raw) == n, 'matrix shape')
    out = []
    for row in raw:
        need(len(row) == m, 'row shape')
        line = []
        for cell in row:
            need(len(cell) == 2, 'interval shape')
            lo, hi = map(q, cell)
            need(lo <= hi, 'reversed interval')
            line.append((lo, hi))
        out.append(line)
    return out


def symmetric(a):
    n = len(a)
    for i in range(n):
        for j in range(i):
            lo = max(a[i][j][0], a[j][i][0])
            hi = min(a[i][j][1], a[j][i][1])
            need(lo <= hi, 'inconsistent symmetric enclosure')
            a[i][j] = a[j][i] = (lo, hi)
    return a


def ab(x):
    return max(abs(x[0]), abs(x[1]))


def lower(a):
    return min(row[i][0] - sum(ab(v) for j,v in enumerate(row) if j != i)
               for i,row in enumerate(a))


def subtract(a,b):
    return (a[0]-b[1], a[1]-b[0])


def scale(k,a):
    need(k >= 0, 'negative scale')
    return (k*a[0], k*a[1])


def cross_norm2(c):
    r = max(sum(map(ab,row)) for row in c)
    s = max(sum(ab(row[j]) for row in c) for j in range(len(c[0])))
    f = sum(ab(v)**2 for row in c for v in row)
    return min(r*s, f)


def gate(raw):
    n,m = len(raw['A']),len(raw['G'])
    A = symmetric(matrix(raw['A'],n,n))
    B = symmetric(matrix(raw['B'],m,m))
    G = symmetric(matrix(raw['G'],m,m))
    C = matrix(raw['C'],n,m)
    h,delta = q(raw['h']),q(raw['delta'])
    need(h > 0 and delta >= 0, 'invalid floor/debit')
    g = lower(G)
    P = [[subtract((delta,delta) if i==j else (F(0),F(0)),A[i][j])
          for j in range(n)] for i in range(n)]
    Q = [[subtract(scale(delta,G[i][j]),B[i][j])
          for j in range(m)] for i in range(m)]
    p,t,k = lower(P),lower(Q),cross_norm2(C)
    ok = g > 0 and p >= 0 and t >= 0 and p*t >= k
    return dict(metric_G_lower=str(g),head_residual_lower=str(p),
                new_residual_lower=str(t),cross_norm_squared_upper=str(k),
                schur_margin=str(p*t-k),conditional_gate=ok,
                transferred_floor=str(h-delta),conditional_positive=ok and h>delta,
                historical_assembly_authenticated=False,head650_release=False,
                crossing_certified=False,RH_certified=False)


def pt(x):
    return [str(x),str(x)]


def example(a,b,c,g,h,d):
    return dict(A=[[pt(a)]],B=[[pt(b)]],C=[[pt(c)]],G=[[pt(g)]],h=str(h),delta=str(d))


def selftest():
    tests = [
        (example(1,1,1,1,4,2),True,True),
        (example(1,1,2,1,4,2),False,False),
        (example(-2,-3,0,1,1,0),True,True),
        (example(0,0,0,0,1,0),False,False),
        (example(1,1,0,1,1,1),True,False),
        (example(0,0,0,1,1,2),True,False),
        (example(0,0,F(1,2),F(1,2),2,1),True,True),
        (example(0,0,1,F(1,2),2,1),False,False),
    ]
    for i,(data,ok,pos) in enumerate(tests):
        r=gate(data)
        need((r['conditional_gate'],r['conditional_positive'])==(ok,pos),f'test {i}')
    data=example(0,0,0,1,2,1); data['C']=[[['-2','2']]]
    need(not gate(data)['conditional_gate'],'wide cross interval')
    data=example(0,0,0,1,2,1); data['A']=[[['1','0']]]
    try: gate(data)
    except ValueError: pass
    else: raise ValueError('reversed interval accepted')
    data=example(0,0,0,1,2,1); data['h']=1.0
    try: gate(data)
    except ValueError: pass
    else: raise ValueError('float accepted')
    # Arbitrary conditioning: E=diag(1/4,1/4), G=I, h=1.
    # R=2^-100, D=T^*ET. Scalar Euclidean debit loses 2^198;
    # physical metric debit is exactly 1/4.
    r=gate(example(F(1,4),F(1,4),0,1,1,F(1,4)))
    need(r['conditional_positive'] and r['transferred_floor']=='3/4','anisotropy')
    print('12/12 synthetic exact-rational tests passed; no historical assembly certified')


if __name__=='__main__':
    if len(sys.argv)==2 and sys.argv[1]=='--selftest': selftest()
    elif len(sys.argv)==2:
        raw=Path(sys.argv[1]).read_bytes()
        result=gate(json.loads(raw))
        result['input_sha256']=sha256(raw).hexdigest()
        print(json.dumps(result,sort_keys=True,indent=2))
    else: raise SystemExit('usage: verify_physical_transfer.py --selftest | input.json')
