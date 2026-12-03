"""V80: certify every listed cell and every omitted gap in the eleven-term table."""
import argparse,csv,hashlib,json
from pathlib import Path
from struct import Struct
from flint import arb,ctx
from NUMERIA_P93V40.spectral_replay import NineTermSymbol,dyadic
from .propose import P,START,STOP
GRID=16*2**14
SUB=GRID//16
PACK=Struct('>QQI')

def check(ok,msg):
    if not ok:raise ArithmeticError(msg)

def rows(path,start=START,stop=STOP):
    with Path(path).open(newline='',encoding='ascii') as f:
        rd=csv.reader(f)
        check(next(rd,None)==['left16','right16','deficit_micro'],'CSV header')
        last=start*16
        for l,r,d in (tuple(map(int,row)) for row in rd):
            check(last<=l<r==l+1<=stop*16 and 0<d<2**32,'invalid listed cell')
            last=r
            yield l,r,d

def cells(path,start=START,stop=STOP):
    cursor=start*16
    for l,r,d in rows(path,start,stop):
        while cursor<l:
            end=min(l,cursor+32)
            yield cursor*SUB,end*SUB,0
            cursor=end
        yield l*SUB,r*SUB,d
        cursor=r
    while cursor<stop*16:
        end=min(stop*16,cursor+32)
        yield cursor*SUB,end*SUB,0
        cursor=end

class ElevenTerm(NineTermSymbol):
    def __init__(self):
        self.twice_pi=2*arb.pi()
        self.log_pi=arb.pi().log()
        self.frequencies=tuple((arb(q).log(),2*arb(p).log()/arb(q).sqrt()) for q,p in P)
        self.mass=sum((a for _,a in self.frequencies),arb(0))
        self.curvature=sum((a*w*w for w,a in self.frequencies),arb(0)).upper()
        self.slopes=tuple((w,a,a*w) for w,a in self.frequencies)
        self.largest_first=tuple(sorted(self.frequencies,key=lambda z:float(z[1].mid()),reverse=True))
    def arch_lower(self,left):
        # Use the same conservative Binet bound as V79, monotone for positive t.
        return ((left/self.twice_pi).log()-2/left**2-1/(3*left)).lower()

def run(path,bits=128):
    path=Path(path)
    check(type(bits) is int and bits>=128,'precision')
    table_sha=hashlib.sha256(path.read_bytes()).hexdigest()
    digest=hashlib.sha256();accepted=[0,0];mins=[None,None];splits=0
    with ctx.workprec(bits):
        sym=ElevenTerm()
        far=(sym.arch_lower(arb(STOP))-2-sym.mass).lower()
        check(far>0,'Binet tail above STOP')
        def prove(l,r,d):
            nonlocal splits
            margin=sym.cell_margin(arb(l)/GRID,arb(r)/GRID,arb(d)/10**6,d==0)
            if margin>0:
                g=int(d>0);accepted[g]+=1
                if mins[g] is None or margin<mins[g]:mins[g]=margin
                digest.update(PACK.pack(l,r,d))
                return
            m=(l+r)//2
            check(m>l,f'unresolved deficit cell {l}/{GRID}..{r}/{GRID}, cap {d}')
            splits+=1;prove(l,m,d);prove(m,r,d)
        cursor=START*GRID
        for l,r,d in cells(path):
            check(l==cursor and r>l,'gap or overlap')
            prove(l,r,d);cursor=r
        check(cursor==STOP*GRID and all(m is not None and m>0 for m in mins),'full coverage')
        check(hashlib.sha256(path.read_bytes()).hexdigest()==table_sha,'table unchanged')
        return {'schema':'NUMERIA.P93V80.ELEVEN_TERM_REPLAY.1','table_sha256':table_sha,
                'status':'certified','start':START,'stop':STOP,'bits':bits,
                'prime_powers':[q for q,p in P],'accepted_omitted':accepted[0],
                'accepted_listed':accepted[1],'subdivisions':splits,
                'minimum_omitted_lower_dyadic':dyadic(mins[0]),
                'minimum_listed_lower_dyadic':dyadic(mins[1]),
                'tail_margin_lower_dyadic':dyadic(far),
                'ordered_leaf_sha256':digest.hexdigest(),
                'scope':'symbol deficit and full gap coverage, not positivity of Weil',
                'crossing_certified':False}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('table',type=Path);p.add_argument('--bits',type=int,default=128);a=p.parse_args()
    print(json.dumps(run(a.table,a.bits),indent=2))
