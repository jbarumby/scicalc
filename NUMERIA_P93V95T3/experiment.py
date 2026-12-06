"""Local Schur elimination with residual-certified low-rank coupling proposals."""
import argparse,hashlib,json,time
from pathlib import Path
from fractions import Fraction as F
from zipfile import ZipFile
from flint import arb,arb_mat,ctx
from NUMERIA_P93V40.precondition import _point_factor,certify_by_congruence
from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V85.prime23 import check
from NUMERIA_P93V89.provenance import enclosure
from NUMERIA_P93V95T.experiment import authenticate
from NUMERIA_P93V95T2.experiment import cross,interval_gate

BITS=768
TT_SHA='133e00857add864ba716b12cd79e0daba2ddce9eb55511b85d664ee756193bf8'

def block(H,i,j,k,l):
    return arb_mat(j-i,l-k,[H[r,s] for r in range(i,j) for s in range(k,l)])

def sym(A):
    check(A.nrows()==A.ncols(),'square symmetric enclosure')
    for i in range(A.nrows()):
        for j in range(i):
            A[i,j]=A[j,i]=A[i,j].intersection(A[j,i])
    return A

def frob(A):
    return sum((abs(x).upper()**2 for x in A.entries()),arb(0)).sqrt().upper()

def proposal(A):
    n=A.nrows()
    L,sc,obstruction=_point_factor(A,arb(0))
    if obstruction is not None:return None,None
    T=L.transpose().inv().mid()
    R=arb_mat(n,n,[(T[i,j]*sc[j]).mid() for i in range(n) for j in range(n)])
    check(all(x.is_exact() for x in R.entries()),'exact dyadic local basis')
    G=sym(R.transpose()*(A*R))
    proof=interval_gate(A,R)
    if not proof['certified']:return None,None
    alpha=arb((int(proof['scaled_floor_lower_dyadic'][0]),proof['scaled_floor_lower_dyadic'][1]))
    check(alpha>0,'strict whitened pivot floor')
    return (R,G,alpha),proof

def schur(D,G,B,alpha,X):
    # X encloses a specified exact product of dyadic factors.
    # This identity holds for every symmetric exact G,B,D in the enclosures.
    check(alpha>0,'positive G floor')
    E=B-G*X
    S=sym(D-X.transpose()*B-B.transpose()*X+X.transpose()*G*X-(E.transpose()*E)*(1/alpha))
    return S,E

def decode(pair):return arb((int(pair[0]),int(pair[1])))

def matrix_floor(A):
    p=certify_by_congruence(A,[A.nrows()],F(0),absolute_bound=True)
    if p['status']!='certified':return None,p
    return decode(p['prefixes'][-1]['absolute_margin_lower_dyadic']),p

def split(H,k):
    n=H.nrows();A=block(H,0,k,0,k);C=block(H,0,k,k,n);D=block(H,k,n,k,n)
    local,proof=proposal(A)
    if local is None:return None,{'status':'inconclusive_local_pivot','size':k}
    R,G,alpha=local
    B=R.transpose()*C
    X=G.mid().solve(B.mid()).mid()
    # In the original column coordinates, compression of X may fail.
    # Normalize columns by the midpoint solution's max absolute entry.
    # This is proposal-only and exact reconstruction is certified below.
    scales=[]
    for j in range(X.ncols()):
        s=max(abs(X[i,j]) for i in range(X.nrows()))
        scales.append(s if s>0 else arb(1))
    Y=arb_mat(X.nrows(),X.ncols(),[(X[i,j]/scales[j]).mid() for i in range(X.nrows()) for j in range(X.ncols())])
    cap=min(X.nrows(),X.ncols())
    candidates=sorted({v for v in (1,2,4,8,12,16,24,32,cap) if v<=cap})
    trials=[];chosen=None
    for rank in candidates:
        L,U=cross(Y,rank,arb((1,-650)))
        # Exact dyadic factors: round the right factor's column scaling,
        # thereby defining a new exact candidate, not an enclosure claim.
        V=arb_mat(U.nrows(),U.ncols(),[(U[i,j]*scales[j]).mid() for i in range(U.nrows()) for j in range(U.ncols())])
        Z=L*V
        S,E=schur(D,G,B,alpha,Z)
        floor,p=matrix_floor(S)
        slots=L.nrows()*L.ncols()+V.nrows()*V.ncols()
        row={'requested_rank':rank,'effective_rank':L.ncols(),'factor_slots':slots,'dense_slots':k*(n-k),
             'residual_frobenius_upper_dyadic':dyadic(frob(E)),'schur_gate':p['status'],
             'certified':floor is not None}
        if floor is not None:
            row['schur_floor_lower_dyadic']=dyadic(floor)
            chosen=(S,E,Z,floor,slots,'factored',L.ncols())
        trials.append(row)
        if chosen is not None:break
    if chosen is None:
        # Exact dense candidate remains independent of any compression.
        S,E=schur(D,G,B,alpha,X)
        floor,p=matrix_floor(S)
        if floor is None:
            return None,{'status':'inconclusive_schur','size':k,'trials':trials,'dense_gate':p}
        chosen=(S,E,X,floor,k*(n-k),'dense',None)
    S,E,Z,floor,slots,kind,rank=chosen
    # True elimination X_true=A^-1 C = R G^-1 B.
    # ||G^-1 B|| <= ||Z|| + ||E||/alpha.
    # Since G >= alpha I, A >= alpha/||R||_F² I.
    a_floor=(alpha/frob(R)**2).lower()
    x_cap=(frob(R)*(frob(Z)+frob(E)/alpha)).upper()
    check(a_floor>0,'positive original pivot floor')
    row={'status':'certified','size':k,'remaining':n-k,'local_gate':proof,'trials':trials,
         'selected_kind':kind,'selected_rank':rank,'selected_slots':slots,'dense_slots':k*(n-k),
         'local_storage_gain':slots<k*(n-k),'pivot_floor_lower_dyadic':dyadic(a_floor),
         'elimination_norm_upper_dyadic':dyadic(x_cap),
         'sufficient_schur_floor_lower_dyadic':dyadic(floor)}
    return (S,a_floor,x_cap),row

def hierarchy(H,panel):
    # Moment block first, then consecutive Legendre panels.
    original=H.nrows();work=H;rows=[];factors=[]
    while work.nrows()>panel or not rows:
        k=12 if not rows else panel
        if work.nrows()<=k:break
        result,row=split(work,k);rows.append(row)
        if result is None:
            return {'status':'inconclusive','panel':panel,'stages':rows}
        work,a,x=result
        factors.append((a,x))
    floor,terminal=matrix_floor(work)
    if floor is None:return {'status':'inconclusive_terminal','panel':panel,'stages':rows,'terminal':terminal}
    for a,x in reversed(factors):
        floor=(min(a,floor)/(1+x)**2).lower()
    check(floor>0,'positive recursive floor')
    selected=sum(r['selected_slots'] for r in rows)
    dense=sum(r['dense_slots'] for r in rows)
    return {'status':'certified','panel':panel,'dimension':original,'stages':rows,'terminal':terminal,
        'absolute_floor_lower_dyadic':dyadic(floor),'coupling_slots':selected,'dense_coupling_slots':dense,
        'nominal_coupling_storage_gain':selected<dense}

def authenticate_tt(path):
    check(hashlib.sha256(path.read_bytes()).hexdigest()==TT_SHA,'pinned V95T2 transport')
    with ZipFile(path) as z:
        names=z.namelist()
        check(len(names)==3 and set(names)=={'SHA256SUMS','tt-experiment.json','replay.log'},'TT membership')
        data={n:z.read(n) for n in names}
    mf={}
    for line in data['SHA256SUMS'].decode('ascii').splitlines():
        h,n=line.split();n=n.removeprefix('./')
        check(n not in mf,'unique manifest names');mf[n]=h
    check(mf=={n:hashlib.sha256(v).hexdigest() for n,v in data.items() if n!='SHA256SUMS'},'TT manifest')
    report=json.loads(data['tt-experiment.json'])
    check(report['schema']=='NUMERIA.P93V95T2.BLOCK_TT.1' and report['both_unmasked_nominal_storage_gain_certified'] is False,'TT context')
    check(all(any(r['unmasked']['certified'] for r in p['trials']) for p in report['parities']),'TT representation passed')
    return mf

def run(archive,tt,out):
    out.mkdir(parents=True,exist_ok=True);head,mf=authenticate(archive);tm=authenticate_tt(tt)
    rows=[]
    with ctx.workprec(BITS):
        for p in head['parities']:
            H=arb_mat([[enclosure(v) for v in row] for row in p['head_lower_intervals']])
            ids=list(range(64,76))+list(range(64))
            H=arb_mat(76,76,[H[i,j] for i in ids for j in ids])
            f,baseline=matrix_floor(H);check(f is not None,'archived 64+12 replay')
            trials=[]
            for panel in (8,16,32,64):
                t=time.monotonic()
                r=hierarchy(H,panel);r['diagnostic_seconds']=time.monotonic()-t
                trials.append(r)
                print(json.dumps({'parity':p['parity'],'panel':panel,'status':r['status'],
                    'coupling_slots':r.get('coupling_slots'),'dense_coupling_slots':r.get('dense_coupling_slots'),
                    'stages':[{k:s.get(k) for k in ('size','remaining','selected_kind','selected_rank','selected_slots','dense_slots','status')} for s in r['stages']]}),flush=True)
            rows.append({'parity':p['parity'],'baseline':baseline,'trials':trials})
    result={'schema':'NUMERIA.P93V95T3.LOCAL_SCHUR.1','v94_manifest':mf,'v95t2_manifest':tm,'bits':BITS,
        'parities':rows,'both_local_schur_certified':all(any(r['status']=='certified' for r in p['trials']) for p in rows),
        'both_nominal_coupling_storage_gain':all(any(r.get('nominal_coupling_storage_gain',False) for r in p['trials']) for p in rows),
        'actual_runtime_or_memory_gain_measured':False,'new_head_assembled':False,'pilot200_certified':False,'crossing_certified':False}
    (out/'local-schur.json').write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('archive','tt','out'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();run(a.archive,a.tt,a.out)
