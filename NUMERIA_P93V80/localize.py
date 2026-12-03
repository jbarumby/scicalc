"""Rational Schur localization on whole connected components.
Float power iterations propose weights only; exact integer replay decides bounds.
A failed reserve is diagnostic, not a failure of the original Weil form.
"""
from fractions import Fraction as F
import argparse,hashlib,json
from pathlib import Path
from math import factorial
import numpy as np
from .replay import rows,check,START,STOP
from NUMERIA_P93V79_POST_CLOSURE.next_nineteen import feasibility
S=2**20
AL=F(1472,1000);A=F(1473,1000)
PI=F(333,106)
def ceil(x):return -(-x.numerator//x.denominator)
def dyadic(pair):
    m,e=pair
    return F(int(m))*F(2)**int(e)

def components(table):
    parts=[];n=0
    for l,r,d in rows(table):
        n+=1
        if parts and parts[-1][1]==l:
            parts[-1][1]=r;parts[-1][2]+=d
        else:parts.append([l,r,d])
    check(parts,'empty deficit table')
    return parts,n

def kernel(parts,refined=True):
    l,r,m=np.array(parts,dtype=np.int64).T
    near=np.array([ceil(S*A*max(1/PI,1-(AL*F(j,16))**2/6+(AL*F(j,16))**4/120)) for j in range(33)],dtype=np.int64)
    cap=ceil(A*S)
    def block(i,j):
        g=np.maximum(0,np.maximum(l[i:j,None]-r[None,:],l[None,:]-r[i:j,None]))
        d=np.maximum(1,g)
        v=np.minimum(cap,(16*S+d-1)//d)
        if refined:
            v=np.where(g<=32,np.minimum(v,near[np.minimum(32,g)]),v)
        su=l[i:j,None]+l[None,:]
        return v+(16*S+su-1)//su
    return block

def candidate(parts,block,mode):
    n=len(parts)
    k=[(14 if m>=16000000 else 2) if mode==0 else (32 if m>=16000000 else 4) if mode==1 else 32 for l,r,m in parts]
    # Round each mass upward at 2^-20: dnu=(k/(k-1))*d(t)dt.
    masses=[ceil(F(m*ki*S,16000000*(ki-1))) for (l,r,m),ki in zip(parts,k,strict=True)]
    mf=np.array(masses,dtype=float)/S
    if n<=6000:
        mat=np.empty((n,n),dtype=float)
        for i in range(0,n,128):mat[i:i+128]=block(i,min(i+128,n))*(mf/S)[None,:]
        w=np.ones(n)
        for _ in range(96):
            w=mat@w
            w/=w.max()
        del mat
    else:
        # Bounded-memory fallback: one positive row-sum proposal.
        w=np.concatenate([block(i,min(i+128,n))@(mf/S) for i in range(0,n,128)])
        w/=w.max()
    wi=np.maximum(1,np.rint(w*2**40)).astype(np.int64).tolist()
    vec=np.array([m*v for m,v in zip(masses,wi,strict=True)],dtype=object)
    cap=F(0);worst=-1
    for i in range(0,n,128):
        sums=block(i,min(i+128,n)).astype(object)@vec
        for j,s in enumerate(sums,i):
            c=F(int(s)*106,333*S*S*wi[j])
            if c>cap:cap,worst=c,j
    return {'scheme':mode,'c_exact':str(cap),'c_display':float(cap),
            'worst_component':worst,'weights':wi,'young_factors':k,'mass_upper_units':masses}

def run(table,certificate):
    table=Path(table);cert=json.loads(Path(certificate).read_text())
    sha=hashlib.sha256(table.read_bytes()).hexdigest()
    check(cert['schema']=='NUMERIA.P93V80.ELEVEN_TERM_REPLAY.1' and cert['status']=='certified' and cert['start']==START and cert['stop']==STOP and cert['table_sha256']==sha,'certified spectral input')
    check(cert['prime_powers']==[2,3,4,5,7,8,9,11,13,16,17] and all(dyadic(cert[x])>0 for x in ('minimum_omitted_lower_dyadic','minimum_listed_lower_dyadic','tail_margin_lower_dyadic')),'spectral margins')
    pre=feasibility();width=F(pre['trial_half_width_exact'])
    check(AL<width<A and AL*2<PI,'new width and Taylor domain')
    def at(q,n):return sum((F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n)),F(0))
    check(16*at(5,16)-4*at(239,17)>PI,'pi lower bound')
    parts,n=components(table);block=kernel(parts)
    trials=[candidate(parts,block,i) for i in range(3)]
    best=min(trials,key=lambda r:F(r['c_exact']))
    c=F(best['c_exact'])
    # Tail loss at N=3450: |s11|<=20 on [0,T], plus edge and pole.
    # e^{3/2}<5 and a<3/2 imply 2a e^a<15 and 2sinh(a)<5.
    # Taylor remainder of e^{x/2} after degree 6899 gives ||Qv||²<15/(6900!)².
    # Odd pole contributes at most 30/(6900!)²; use 72 conservatively.
    norm=16000000
    check(F(pre['edge_cutoff'])/PI<norm and pre['low_symbol_absolute_bound']==20 and pre['test_cut_per_parity']==3450,'preflight binding')
    loss=20*dyadic(pre['concentration_upper_dyadic'])+dyadic(pre['edge_gamma_upper_dyadic'])*norm+dyadic(pre['edge_epsilon_upper_dyadic'])+F(72,factorial(6900)**2)
    check(loss<F(1,10**30),'total tail loss budget')
    mu=2-c-F(1,10**30)
    return {'schema':'NUMERIA.P93V80.LOCALIZATION.1','table_sha256':sha,'width_exact':str(width),
            'positive_cells':n,'components':len(parts),'largest_component_cells':max(r-l for l,r,m in parts),
            'last_deficit_right16':parts[-1][1],'trials':trials,'best_scheme':best['scheme'],
            'c_exact':str(c),'c_display':float(c),'tail_loss_upper':'1/1000000000000000000000000000000',
            'tail_floor_exact':str(mu) if mu>0 else None,'positive_localization_reserve':mu>0,
            'status':'positive_reserve' if mu>0 else 'inconclusive_localization',
            'scope':'conditional on eleven-term replay and localization lemma; new GL and heads pending',
            'crossing_certified':False}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('table',type=Path);p.add_argument('certificate',type=Path);a=p.parse_args()
    print(json.dumps(run(a.table,a.certificate),indent=2))
