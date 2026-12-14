"""Synthetic 612+50 sparse diagonal benchmark, not historical data."""
import json,time
from verify_weighted_schur import example,gate,need
n,m=612,50
p=[1]+[100]*(n-1)
P=[[p[i] if i==j else 0 for j in range(n)] for i in range(n)]
Q=[[2 if i==j else 0 for j in range(m)] for i in range(m)]
C=[[10 if i==j+1 else 0 for j in range(m)] for i in range(n)]
X=[[0]*m for i in range(n)]
a=example(P,Q,C,X,p)
t=time.perf_counter(); r=gate(a); elapsed=time.perf_counter()-t
need(r['conditional_positive'] and r['schur_diagnostic']=='1','benchmark failed')
print(json.dumps(dict(dimension=n+m,head=n,extension=m,synthetic=True,conditional_positive=True,schur_diagnostic=r['schur_diagnostic'],seconds=round(elapsed,3),historical_assembly_authenticated=False),sort_keys=True))
