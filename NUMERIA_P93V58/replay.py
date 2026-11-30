"""Arb replay of every positive and omitted cell for the ten-term symbol."""
import argparse,csv,hashlib,json
from pathlib import Path
from struct import Struct
from flint import arb,acb,ctx
from NUMERIA_P93V40.spectral_replay import NineTermSymbol,dyadic
from .propose import P,START,STOP
from .schur import check,components
GRID=16*2**14; SUB=GRID//16; PACK=Struct('>QQI')
class TenTerm(NineTermSymbol):
    def __init__(self):
        self.twice_pi=2*arb.pi();self.log_pi=arb.pi().log()
        self.frequencies=tuple((arb(q).log(),2*arb(p).log()/arb(q).sqrt()) for q,p in P)
        self.mass=sum((a for _,a in self.frequencies),arb(0))
        self.curvature=sum((a*w*w for w,a in self.frequencies),arb(0)).upper()
        self.slopes=tuple((w,a,a*w) for w,a in self.frequencies)
        self.largest_first=tuple(sorted(self.frequencies,key=lambda z:z[1],reverse=True))
    def arch_lower(self,left):
        if left<4500:
            return (acb(arb(1)/4,left/2).digamma().real-self.log_pi).lower()
        return super().arch_lower(left)

def cells(path):
    raw,_,_,_=components(path)
    cursor=START*16
    for l,r,d in (tuple(map(int,row)) for row in list(csv.reader(raw.decode().splitlines()))[1:]):
        while cursor<l:
            end=min(l,cursor+32);yield cursor*SUB,end*SUB,0;cursor=end
        yield l*SUB,r*SUB,d;cursor=r
    while cursor<STOP*16:
        end=min(STOP*16,cursor+32);yield cursor*SUB,end*SUB,0;cursor=end

def run(path,bits=128):
    digest=hashlib.sha256();accepted=[0,0];mins=[None,None];splits=0
    with ctx.workprec(bits):
        sym=TenTerm()
        far=(sym.arch_lower(arb(STOP))-2-sym.mass).lower()
        check(far>0,'analytic tail above STOP')
        def prove(l,r,d):
            nonlocal splits
            margin=sym.cell_margin(arb(l)/GRID,arb(r)/GRID,arb(d)/10**6,d==0)
            if margin>0:
                g=int(d>0);accepted[g]+=1
                if mins[g] is None or margin<mins[g]:mins[g]=margin
                digest.update(PACK.pack(l,r,d));return
            m=(l+r)//2
            check(m>l,f'unresolved deficit cell {l}/{GRID} cap {d}')
            splits+=1;prove(l,m,d);prove(m,r,d)
        cursor=START*GRID
        for l,r,d in cells(path):
            check(l==cursor and r>l,'gap or overlap in coverage')
            prove(l,r,d);cursor=r
        check(cursor==STOP*GRID and all(m is not None and m>0 for m in mins),'complete coverage')
        return {'schema':'NUMERIA.P93V58.SPECTRAL_REPLAY.1','table_sha256':hashlib.sha256(Path(path).read_bytes()).hexdigest(),'status':'certified','start':START,'stop':STOP,'bits':bits,'accepted_omitted':accepted[0],'accepted_listed':accepted[1],'subdivisions':splits,'minimum_omitted_lower_dyadic':dyadic(mins[0]),'minimum_listed_lower_dyadic':dyadic(mins[1]),'tail_margin_lower_dyadic':dyadic(far),'ordered_leaf_sha256':digest.hexdigest(),'scope':'ten-term deficits and nonnegative analytic tail only; no positivity of Weil'}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('table');p.add_argument('--bits',type=int,default=128);a=p.parse_args();print(json.dumps(run(a.table,a.bits),indent=2))
