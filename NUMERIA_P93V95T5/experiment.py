"""Panel-streamed congruence certificate for exact hierarchical factors.

Does not assemble the full preconditioner or transformed matrix in the
streamed verifier. Original H remains dense. Compare against dense replay.
"""
import argparse,hashlib,json,time,statistics
from fractions import Fraction as F
from pathlib import Path
from zipfile import ZipFile
from flint import arb,arb_mat,ctx
from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V85.prime23 import check
from NUMERIA_P93V89.provenance import enclosure
from NUMERIA_P93V95T.experiment import authenticate
from NUMERIA_P93V95T2.experiment import interval_gate
from NUMERIA_P93V95T4.experiment import restore,compose

BITS=768
SHA='0ef1d5a359c42224c364c56d5e4ba8dcac7a2bf4e131d50f120523d10a7b365e'

def audit(path):
    check(hashlib.sha256(path.read_bytes()).hexdigest()==SHA,'V95T4 pinned ZIP')
    with ZipFile(path) as z:
        names=z.namelist()
        check(len(names)==3 and set(names)=={'SHA256SUMS','global-residual.json','replay.log'},'exact members')
        data={n:z.read(n) for n in names}
    mf={}
    for line in data['SHA256SUMS'].decode('ascii').splitlines():
        h,n=line.split();n=n.removeprefix('./')
        check(n not in mf,'unique manifest');mf[n]=h
    check(mf=={n:hashlib.sha256(v).hexdigest() for n,v in data.items() if n!='SHA256SUMS'},'full manifest')
    r=json.loads(data['global-residual.json'])
    check(r['schema']=='NUMERIA.P93V95T4.GLOBAL_RESIDUAL.1' and r['both_hierarchical_global_certified'] is True
          and r['both_nominal_full_factor_gain'] is True and r['bits']==BITS,'V95T4 context')
    check([p['parity'] for p in r['parities']]==[0,1],'complete parities')
    for p in r['parities']:
        check([t['panel'] for t in p['trials']]==[8,16,32,64],'all panel trials')
        check(all(t['status']=='certified' and t['global_replay']['certified'] is True and t['total_nominal_slots']==2234 for t in p['trials']),'V95T4 certificates')
    return r,mf

def geometry(stages):
    n=sum(s['R'].nrows() for s in stages)
    offset=0;result=[]
    for i,s in enumerate(stages):
        R=s['R'];k=R.nrows();tail=n-offset-k
        check(k>0 and R.ncols()==k,'square local factor')
        check(all(x.is_exact() for x in R.entries()),'exact local factor')
        if tail==0:
            check(i==len(stages)-1 and s['X'] is None and s['factors'] is None,'terminal stage')
        elif s['factors'] is None:
            X=s['X']
            check(X is not None and X.nrows()==k and X.ncols()==tail and all(x.is_exact() for x in X.entries()),'dense exact shear')
        else:
            L,V=s['factors']
            check(L.nrows()==k and L.ncols()==V.nrows() and V.ncols()==tail and all(x.is_exact() for x in L.entries()+V.entries()),'exact rank shear')
        result.append((offset,k,s));offset+=k
    check(offset==n,'factor geometry')
    return n,result

def rows(A,l,r):
    return arb_mat(r-l,A.ncols(),[A[i,j] for i in range(l,r) for j in range(A.ncols())])

def apply_stage(A,offset,k,s,transpose):
    n,b=A.nrows(),A.ncols();R=s['R'];end=offset+k
    top=rows(A,offset,end)
    if end==n:
        T=(R.transpose() if transpose else R)*top
        return arb_mat(n,b,[A[i,j] if i<offset else T[i-offset,j] for i in range(n) for j in range(b)])
    B=rows(A,end,n)
    if transpose:
        T=R.transpose()*top
        if s['factors'] is None:
            U=B-s['X'].transpose()*T
        else:
            L,V=s['factors'];U=B-V.transpose()*(L.transpose()*T)
    else:
        if s['factors'] is None:
            T=R*(top-s['X']*B)
        else:
            L,V=s['factors'];T=R*(top-L*(V*B))
        U=B
    return arb_mat(n,b,[A[i,j] if i<offset else T[i-offset,j] if i<end else U[i-end,j]
                       for i in range(n) for j in range(b)])

def apply(A,layout,transpose=False):
    # R_total=W0...Wlast. Apply rightmost first for R_total;
    # apply W0^T first for R_total^T.
    stages=layout if transpose else reversed(layout)
    for offset,k,s in stages:
        A=apply_stage(A,offset,k,s,transpose)
    return A

def streamed(H,stages,b,reference=None):
    n,layout=geometry(stages)
    check(H.nrows()==H.ncols()==n and 1<=b<=n,'matching head and panel')
    sums=[arb(0) for _ in range(n)];frob=arb(0)
    for l in range(0,n,b):
        r=min(l+b,n);w=r-l
        E=arb_mat(n,w,[int(i==j) for i in range(n) for j in range(l,r)])
        P=apply(E,layout)
        frob+=sum((abs(x).upper()**2 for x in P.entries()),arb(0))
        G=apply(H*P,layout,transpose=True)
        check(all(x.is_finite() for x in G.entries()),'finite interval product')
        if reference is not None:
            check(all(G[i,j-l].overlaps(reference[i,j]) for i in range(n) for j in range(l,r)),'dense and streamed congruence overlap')
        for i in range(n):
            sums[i]+=sum((abs(G[i,j-l]-int(i==j)).upper() for j in range(l,r)),arb(0))
    bound=max(x.upper() for x in sums);margin=(1-bound).lower();frob=frob.upper()
    result={'certified':bool(margin>0),'residual_norm_upper_dyadic':dyadic(bound),
            'congruence_floor_lower_dyadic':dyadic(margin),'R_frobenius_squared_upper_dyadic':dyadic(frob),
            'panel_width':b,'maximum_single_work_panel_slots':n*b,
            'dense_preconditioner_slots_avoided':n*n,
            'dense_transformed_matrix_slots_avoided':n*n}
    if margin>0:
        check(frob>0,'positive norm bound')
        result['absolute_floor_lower_dyadic']=dyadic((margin/frob).lower())
    return result

def run(archive,chain,out):
    out.mkdir(parents=True,exist_ok=True)
    h,mf=authenticate(archive);t,tm=audit(chain)
    records=[]
    with ctx.workprec(BITS):
        for p,q in zip(h['parities'],t['parities'],strict=True):
            check(p['parity']==q['parity'],'parity binding')
            H=arb_mat([[enclosure(v) for v in row] for row in p['head_lower_intervals']])
            ids=list(range(64,76))+list(range(64));H=arb_mat(76,76,[H[i,j] for i in ids for j in ids])
            trials=[]
            for tr in q['trials']:
                stages=restore(tr['saved_chain'])
                # Baseline includes dense reconstruction, same exact candidate.
                times=[]
                for _ in range(3):
                    start=time.monotonic();R=compose(stages);dense=interval_gate(H,R);times.append(time.monotonic()-start)
                check(dense['certified'],'historical factor replay')
                ref=R.transpose()*(H*R)
                rows_out=[]
                for b in (4,8,16,32):
                    # Overlap is a separate cross-check outside the timed run.
                    proof=streamed(H,stages,b,ref)
                    elapsed=[]
                    for _ in range(3):
                        start=time.monotonic();replay=streamed(H,stages,b);elapsed.append(time.monotonic()-start)
                    check(proof==replay,'deterministic streamed replay')
                    row={'proof':proof,'median_seconds':statistics.median(elapsed),
                         'dense_median_seconds':statistics.median(times),'congruence_overlap_verified':True}
                    rows_out.append(row)
                    print(json.dumps({'parity':p['parity'],'factor_panel':tr['panel'],'column_panel':b,
                         'certified':proof['certified'],'residual_norm_upper':float(arb((int(proof['residual_norm_upper_dyadic'][0]),proof['residual_norm_upper_dyadic'][1]))),
                         'streamed_seconds':row['median_seconds'],'dense_seconds':row['dense_median_seconds'],
                         'single_panel_slots':76*b}),flush=True)
                trials.append({'factor_panel':tr['panel'],'dense_replay':dense,'streamed':rows_out})
            records.append({'parity':p['parity'],'trials':trials})
    result={'schema':'NUMERIA.P93V95T5.STREAMED_CONGRUENCE.1','source_v94_manifest':mf,'source_t4_manifest':tm,
            'bits':BITS,'parities':records,'both_streamed_certified':all(any(r['proof']['certified'] for t in p['trials'] for r in t['streamed']) for p in records),
            'timings_measured_on_this_runner':True,'peak_process_memory_measured':False,'new_head_assembled':False,
            'pilot200_certified':False,'crossing_certified':False}
    (out/'streamed.json').write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('archive','chain','out'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();run(a.archive,a.chain,a.out)
