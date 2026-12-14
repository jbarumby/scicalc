"""Exact integer replay of historical GL24 ordinary sums (not fresh quadrature).
Authenticate every ZIP before parsing, all member manifests and shard bindings.
Use exact dyadic endpoints on a common lattice; intersect transpose intervals.
Never infer operator equality from overlap alone.
"""
import csv,gzip,hashlib,io,json,os,subprocess,sys
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
from zipfile import ZipFile
BITS=4096
ROOT=Path(__file__).resolve().parent
CAT=json.loads((ROOT/'artifacts.json').read_text())
SOURCE=Path('historical-v97/NUMERIA_P93V87')
OUT=Path('ordinary-replay-results')
def need(c,m):
    if not c:raise ArithmeticError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def file_sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def get(v,name):
    a=CAT[str(v)]['artifacts'][name]
    path=Path('archive-cache')/f'{v}-{name}.zip'
    path.parent.mkdir(exist_ok=True)
    if not path.exists():
        subprocess.run(['curl','--fail','--silent','--show-error','--location','--retry','3',
            '-H','Authorization: Bearer '+os.environ['GH_TOKEN'],
            '-H','Accept: application/vnd.github+json',
            '-o',str(path),f'https://api.github.com/repos/jbarumby/scicalc/actions/artifacts/{a["id"]}/zip'],check=True)
    need(path.stat().st_size==a['size'] and file_sha(path)==a['sha256'],f'ZIP pin {v} {name}')
    return path
def members(path):
    with ZipFile(path) as z:
        names=z.namelist();need(len(names)==len(set(names)),'duplicate ZIP member')
        manifest={}
        for line in z.read('SHA256SUMS').decode('ascii').splitlines():
            h,n=line.split();n=n.removeprefix('./')
            need(n not in manifest,'duplicate manifest member');manifest[n]=h
        need(set(manifest)==set(names)-{'SHA256SUMS'},'manifest coverage')
        for n,h in manifest.items():
            with z.open(n) as f:need(hashlib.file_digest(f,'sha256').hexdigest()==h,'member pin '+n)
    return manifest
def readgz(path,n):
    with ZipFile(path) as z:
        with z.open(n) as f:
            with gzip.GzipFile(fileobj=f) as g:return json.load(g)
def final(v):
    name={95:'v95a-pilot200',96:'v96-incremental400',97:'v97-incremental600'}[v]
    p=get(v,name);mf=members(p)
    h=readgz(p,'joint.json.gz');o=readgz(p,'ordinary.json.gz')
    need(h['ordinary_sha256']==mf['ordinary.json.gz'] and h['prepared_sha256']==o['prepared_sha256'],'head/ordinary binding')
    need(h['modes']=={95:200,96:400,97:600}[v] and h['rank']==12 and h['bits']==768,'historical head dimensions')
    return o,mf
def cells():
    z=SOURCE/'evidence/v86-table.zip'
    need(file_sha(z)=='2e117f8bd71205c6a3d875497f34465630034f918aa5a7031ca0de5a97185553','table ZIP')
    with ZipFile(z) as a:raw=a.read('deficit12.csv')
    locraw=(SOURCE/'localization.json').read_bytes()
    need(sha(locraw)=='cee5f89f984e6e9acf7ba2b453f543bf6607e309aa6cea4062e54509e801443e','localization source pin')
    loc=json.loads(locraw)
    need(sha(raw)==loc['table_sha256'],'CSV pin')
    rows=csv.reader(io.StringIO(raw.decode('ascii')))
    need(next(rows)==['left16','right16','deficit_micro'],'CSV header')
    groups=[]
    for l,r,d in (tuple(map(int,row)) for row in rows):
        need(r==l+1 and d>0,'positive cell')
        if not groups or l>groups[-1][-1][1]+32:groups.append([])
        groups[-1].append((l,r,d))
    need(len(groups)==5157 and loc['exceptional_blocks']==[68,175,424],'group partition')
    ordinary=[g for i,g in enumerate(groups) if i not in [68,175,424]]
    fac=loc['ordinary_young_factors']
    need(len(fac)==len(ordinary)==5154 and min(fac)>1,'ordinary factors')
    c=[(l,k*d) for g,k in zip(ordinary,fac,strict=True) for l,r,d in g]
    need(len(c)==36990,'cell count')
    return c
def dy(pair):
    m,e=map(int,pair)
    if not m:return 0
    need(e+BITS>=0,'lattice too coarse; increase BITS rather than round')
    return m<<(e+BITS)
def interval(pair):
    l,u=map(dy,pair);need(l<=u,'ordered interval');return l,u
def blank(n,m):
    return [[(0,0) for j in range(m)] for i in range(n)]
def add(A,rows):
    need(len(A)==len(rows),'row count')
    for a,r in zip(A,rows,strict=True):
        need(len(a)==len(r),'column count')
        for j,b in enumerate(r):
            l,u=interval(b);a[j]=(a[j][0]+l,a[j][1]+u)
def exact(rows,n,m):
    A=blank(n,m);add(A,rows);return A
def sym(A):
    for i in range(len(A)):
        for j in range(i):
            l=max(A[i][j][0],A[j][i][0]);u=min(A[i][j][1],A[j][i][1])
            need(l<=u,'disjoint transpose');A[i][j]=A[j][i]=(l,u)
    return A
def join(A,C,D,old):
    n=old+200+12
    ids=list(range(old))+list(range(old+12,n))+list(range(old,old+12))
    def at(i,j):
        k=old+12
        if i<k and j<k:return A[i][j]
        if i<k:return C[i][j-k]
        if j<k:return C[j][i-k]
        return D[i-k][j-k]
    return sym([[at(i,j) for j in ids] for i in ids])
def compare(A,B):
    n=len(A);need(len(B)==n and all(len(r)==n for r in B),'archive dimensions')
    c=o=d=eq=0;sq=0;worst=0
    for i in range(n):
        for j in range(n):
            l,u=A[i][j];a,b=interval(B[i][j])
            c+=a<=l<=u<=b
            eq+=(l,u)==(a,b)
            o+=max(l,a)<=min(u,b)
            d+=max(l,a)>min(u,b)
            gap=max(abs(l-b),abs(u-a));sq+=gap*gap;worst=max(worst,gap)
    root=isqrt(sq);root+=root*root<sq
    return {'entries':n*n,'contained':c,'identical':eq,'overlaps':o,'disjoint':d,
            'difference_frobenius_upper_dyadic':[str(root),-BITS],
            'difference_max_upper_dyadic':[str(worst),-BITS]}
def main(v):
    OUT.mkdir(exist_ok=True)
    n={95:200,96:400,97:600}[v];count={95:8,96:16,97:24}[v]
    old=n-200;rank=12
    target,mf=final(v)
    prev=None
    if v>95:
        prev,pmf=final(v-1)
        need(target[f'reused_v{v-1}_ordinary_sha256']==pmf['ordinary.json.gz'],'previous ordinary hash')
    cs=cells();mass=0;receipts=[]
    C=[blank(old+rank,200) for _ in range(2)] if old else None
    D=[blank(200,200) for _ in range(2)] if old else None
    A=[blank(n+rank,n+rank) for _ in range(2)] if not old else None
    for i in range(count):
        path=get(v,f'ordinary-{i}')
        sm=members(path);member=f'shard-{i}.json.gz'
        need(set(sm)=={member},'shard membership')
        if v>95:need(sm[member]==target['shard_sha256'][i],'shard bound to final')
        s=readgz(path,member)
        l=len(cs)*i//count;r=len(cs)*(i+1)//count
        part=cs[l:r];partmass=sum(d for _,d in part);mass+=partmass
        dig=sha(json.dumps(part,separators=(',',':')).encode())
        expected='NUMERIA.P93V95A.ORDINARY_SHARD.1' if v==95 else f'NUMERIA.P93V{v}.INCREMENTAL_SHARD.1'
        need(s['schema']==expected and s['prepared_sha256']==target['prepared_sha256'] and s['index']==i
             and s['start']==l and s['stop']==r and s['cells_sha256']==dig and s['modes']==n
             and s['order']==24 and s['bits']==768 and F(s['mass_exact'])==F(partmass,16000000),'shard context')
        need(len(s['parities'])==2,'parity count')
        if old:need(s['old_modes']==old,'old modes')
        for p in range(2):
            if old:
                add(C[p],s['parities'][p]['cross']);add(D[p],s['parities'][p]['new'])
            else:add(A[p],s['parities'][p])
        receipts.append({'index':i,'start':l,'stop':r,'mass_exact':str(F(partmass,16000000)),'sha256':sm[member]})
        print(v,i,'authenticated and added',flush=True)
        del s
        path.unlink()
    need(F(mass,16000000)==F(target['mass_exact']),'mass total')
    result=[]
    for p in range(2):
        mat=join(exact(prev['parities'][p],old+rank,old+rank),C[p],sym(D[p]),old) if old else sym(A[p])
        r=compare(mat,target['parities'][p]);r['parity']=p;result.append(r)
    out={'version':v,'modes':n,'cells':len(cs),'shards':count,'mass_exact':str(F(mass,16000000)),
         'lattice_bits':BITS,'receipts':receipts,'comparisons':result,
         'fresh_quadrature_replayed':False,'head650_release':False,'crossing_certified':False,'RH_certified':False,
         'finite_weil_space_certified':False}
    (OUT/f'v{v}-ordinary-replay.json').write_text(json.dumps(out,indent=2)+'\n')
    need(all(x['disjoint']==0 for x in result),'disjoint replay')
if __name__=='__main__':
    sys.set_int_max_str_digits(0);main(int(sys.argv[1]))
