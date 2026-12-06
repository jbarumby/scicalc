"""Hierarchical factor proposals, checked by one global interval congruence."""
import argparse,hashlib,json,time
from fractions import Fraction as F
from pathlib import Path
from zipfile import ZipFile
from flint import arb,arb_mat,ctx
from NUMERIA_P93V40.precondition import _point_factor,certify_by_congruence
from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V85.prime23 import check
from NUMERIA_P93V89.provenance import enclosure
from NUMERIA_P93V95T.experiment import authenticate
from NUMERIA_P93V95T2.experiment import cross,interval_gate
from NUMERIA_P93V95T3.experiment import block,sym

BITS=768
T3_SHA='d07940d16bb480e156fdb8bce1522d8b6fafac387c0dff5d0dceddfce5801ddf'

def authenticate_t3(path):
    check(hashlib.sha256(path.read_bytes()).hexdigest()==T3_SHA,'V95T3 pinned transport')
    with ZipFile(path) as z:
        names=z.namelist()
        check(len(names)==3 and set(names)=={'SHA256SUMS','local-schur.json','replay.log'},'V95T3 exact members')
        data={n:z.read(n) for n in names}
    mf={}
    for line in data['SHA256SUMS'].decode('ascii').splitlines():
        h,n=line.split();n=n.removeprefix('./')
        check(n not in mf,'unique manifest');mf[n]=h
    check(mf=={n:hashlib.sha256(v).hexdigest() for n,v in data.items() if n!='SHA256SUMS'},'V95T3 manifest')
    r=json.loads(data['local-schur.json'])
    check(r['schema']=='NUMERIA.P93V95T3.LOCAL_SCHUR.1' and r['both_local_schur_certified'] is True
          and r['both_nominal_coupling_storage_gain'] is True,'V95T3 result')
    for p in r['parities']:
        trial=next(t for t in p['trials'] if t['panel']==64)
        check(trial['status']=='certified' and trial['coupling_slots']==76 and trial['dense_coupling_slots']==768
              and trial['stages'][0]['selected_rank']==1,'rank-one local certificate')
    return mf

def exact_whitener(A):
    n=A.nrows()
    L,sc,obstruction=_point_factor(A,arb(0))
    if obstruction is not None:return None
    T=L.transpose().inv().mid()
    return arb_mat(n,n,[(T[i,j]*sc[j]).mid() for i in range(n) for j in range(n)])

def point_chain(H,panel,first=12):
    """Propose all stages using point arithmetic only, never certify here."""
    P=H.mid();stages=[]
    while True:
        n=P.nrows();k=min(first if not stages else panel,n)
        A=block(P,0,k,0,k)
        R=exact_whitener(A)
        if R is None:return None
        if k==n:
            stages.append({'R':R,'X':None,'factors':None})
            return stages
        C=block(P,0,k,k,n);D=block(P,k,n,k,n)
        G=sym(R.transpose()*(A*R)).mid()
        B=(R.transpose()*C).mid()
        X=G.solve(B).mid()
        stages.append({'R':R,'X':X,'factors':None})
        # Rounded point proposal for the next Schur; no interval proof
        # and no mathematical lower bound is inferred from this operation.
        W=D-X.transpose()*B-B.transpose()*X+X.transpose()*G*X
        P=arb_mat(n-k,n-k,[W[max(i,j),min(i,j)].mid() for i in range(n-k) for j in range(n-k)])

def compose(stages):
    """Enclose the exact product of the specified dyadic stage factors.

    W_i = [[R_i, -R_i X_i],[0,I]], with X_i either exact dense or
    the exact product of two dyadic factors. No intermediate midpoints.
    """
    tail=None
    for s in reversed(stages):
        R=s['R'];k=R.nrows()
        if tail is None:
            check(s['X'] is None,'terminal factor')
            tail=arb_mat(R);continue
        X=s['X'] if s['factors'] is None else s['factors'][0]*s['factors'][1]
        n=tail.nrows()
        check(X.nrows()==k and X.ncols()==n,'shear shape')
        U=-(R*(X*tail))
        tail=arb_mat(k+n,k+n,[R[i,j] if i<k and j<k else U[i,j-k] if i<k
                              else arb(0) if j<k else tail[i-k,j-k]
                              for i in range(k+n) for j in range(k+n)])
    return tail

def coupling_factors(X,rank):
    k,n=X.nrows(),X.ncols()
    scales=[max(abs(X[i,j]) for i in range(k)) for j in range(n)]
    scales=[v if v>0 else arb(1) for v in scales]
    Y=arb_mat(k,n,[(X[i,j]/scales[j]).mid() for i in range(k) for j in range(n)])
    L,U=cross(Y,rank,arb((1,-650)))
    V=arb_mat(U.nrows(),n,[(U[i,j]*scales[j]).mid() for i in range(U.nrows()) for j in range(n)])
    check(all(x.is_exact() for x in L.entries()+V.entries()),'exact shear factors')
    return L,V

def encode(M):
    return {'rows':M.nrows(),'cols':M.ncols(),'dyadics':[dyadic(x) for x in M.entries()]}

def stored_chain(stages):
    rows=[]
    for s in stages:
        r={'local_R':encode(s['R'])}
        if s['X'] is None:r['kind']='terminal'
        elif s['factors'] is None:r.update({'kind':'dense','X':encode(s['X'])})
        else:r.update({'kind':'rank_factor','L':encode(s['factors'][0]),'V':encode(s['factors'][1])})
        rows.append(r)
    return rows

def decode_matrix(r):
    M=arb_mat(r['rows'],r['cols'],[arb((int(m),e)) for m,e in r['dyadics']])
    check(all(x.is_exact() for x in M.entries()),'exact saved factor')
    return M

def restore(rows):
    stages=[]
    for s in rows:
        R=decode_matrix(s['local_R'])
        if s['kind']=='terminal':stages.append({'R':R,'X':None,'factors':None})
        elif s['kind']=='dense':stages.append({'R':R,'X':decode_matrix(s['X']),'factors':None})
        else:
            check(s['kind']=='rank_factor','valid stage type')
            L,V=decode_matrix(s['L']),decode_matrix(s['V'])
            stages.append({'R':R,'X':arb_mat(L.nrows(),V.ncols()),'factors':(L,V)})
    return stages

def experiment(H,panel):
    stages=point_chain(H,panel)
    if stages is None:return {'status':'inconclusive_point_chain','panel':panel}
    baseline=interval_gate(H,compose(stages))
    if not baseline['certified']:return {'status':'inconclusive_dense_chain','panel':panel,'dense_chain':baseline}
    trials=[]
    dense=sum(s['X'].nrows()*s['X'].ncols() for s in stages if s['X'] is not None)
    for i,s in enumerate(stages[:-1]):
        X=s['X'];k,n=X.nrows(),X.ncols();rows=[]
        for rank in sorted({r for r in (1,2,3,4,6,8,12,16,24,32) if r<=min(k,n) and r*(k+n)<k*n}):
            L,V=coupling_factors(X,rank)
            slots=L.nrows()*L.ncols()+V.nrows()*V.ncols()
            if slots>=k*n:continue
            s['factors']=(L,V)
            proof=interval_gate(H,compose(stages))
            rows.append({'rank_cap':rank,'rank':L.ncols(),'slots':slots,'global_gate':proof})
            if proof['certified']:break
            s['factors']=None
        selected=s['factors']
        slots=k*n if selected is None else sum(M.nrows()*M.ncols() for M in selected)
        trials.append({'stage':i,'pivot':k,'tail':n,'dense_slots':k*n,'selected_slots':slots,
                       'selected_rank':None if selected is None else selected[0].ncols(),'rank_trials':rows})
    # Replay from serialized exact factors, with a single interval gate on H.
    record=stored_chain(stages)
    final=interval_gate(H,compose(restore(record)))
    check(final['certified'],'saved candidate global replay')
    saved=sum(r['selected_slots'] for r in trials)
    local=sum(sum(not x.is_zero() for x in s['R'].entries()) for s in stages)
    total=local+saved
    # Include local triangular factors in full scalar-slot count. This
    # is not byte-level memory or time and does not include verification.
    return {'status':'certified','panel':panel,'dense_chain':baseline,'global_replay':final,
             'stages':trials,'saved_chain':record,'coupling_slots':saved,'dense_coupling_slots':dense,
             'local_triangular_nonzero_slots':local,'total_nominal_slots':total,
             'dense_triangular_baseline_slots':H.nrows()*(H.nrows()+1)//2,
             'nominal_coupling_gain':saved<dense,
             'nominal_full_factor_gain':total<H.nrows()*(H.nrows()+1)//2}

def run(archive,t3,out):
    out.mkdir(parents=True,exist_ok=True);head,mf=authenticate(archive);tm=authenticate_t3(t3)
    rows=[]
    with ctx.workprec(BITS):
        for p in head['parities']:
            H=arb_mat([[enclosure(v) for v in row] for row in p['head_lower_intervals']])
            ids=list(range(64,76))+list(range(64))
            H=arb_mat(76,76,[H[i,j] for i in ids for j in ids])
            base=certify_by_congruence(H,[76],F(0),absolute_bound=True)
            check(base['status']=='certified','historical replay')
            trials=[]
            for panel in (8,16,32,64):
                t=time.monotonic()
                r=experiment(H,panel);r['diagnostic_seconds']=time.monotonic()-t
                trials.append(r)
                print(json.dumps({'parity':p['parity'],'panel':panel,'status':r['status'],
                   'coupling_slots':r.get('coupling_slots'),'dense_coupling_slots':r.get('dense_coupling_slots'),
                   'total_nominal_slots':r.get('total_nominal_slots'),
                   'stages':[{k:s[k] for k in ('pivot','tail','selected_rank','selected_slots','dense_slots')} for s in r.get('stages',[])]}),flush=True)
            rows.append({'parity':p['parity'],'baseline':base,'trials':trials})
    result={'schema':'NUMERIA.P93V95T4.GLOBAL_RESIDUAL.1','v94_manifest':mf,'v95t3_manifest':tm,'bits':BITS,'parities':rows,
       'both_hierarchical_global_certified':all(any(t['status']=='certified' for t in p['trials']) for p in rows),
       'both_nominal_full_factor_gain':all(any(t.get('nominal_full_factor_gain',False) for t in p['trials']) for p in rows),
       'actual_runtime_or_memory_gain_measured':False,'new_head_assembled':False,'pilot200_certified':False,'crossing_certified':False}
    (out/'global-residual.json').write_text(json.dumps(result,separators=(',',':'))+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('archive','t3','out'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();run(a.archive,a.t3,a.out)
