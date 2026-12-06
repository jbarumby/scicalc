"""Experimental block TT cross factorization with rigorous interval congruence.

Only the Legendre triangular inverse is compressed; the moment block and
coupling are kept as exact dyadic midpoint proposals. No new head is built.
"""
import argparse,hashlib,json,time
from fractions import Fraction as F
from pathlib import Path
from zipfile import ZipFile
from flint import arb,arb_mat,ctx
from NUMERIA_P93V40.precondition import _point_factor,certify_by_congruence
from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V85.prime23 import check
from NUMERIA_P93V89.provenance import enclosure
from NUMERIA_P93V95T.experiment import authenticate,gate as exact_gate

BITS=768
N=64
RANK=12
CAPS=(4,8,16,24,32,48,64)
SOURCE_T_SHA='3d95bada1b42c5b277496a9420640ca834d0c5dfd15f809e081ac47e458be240'

def tensor_index(i,j,sites):
    """Interleave row and column binary digits, most significant first."""
    k=0
    for b in range(sites-1,-1,-1):
        k=4*k+2*((i>>b)&1)+((j>>b)&1)
    return k

def flatten(A,sites):
    d=1<<sites
    check(A.nrows()==A.ncols()==d,'binary tensor matrix dimension')
    out=[arb(0)]*(d*d)
    for i in range(d):
        for j in range(d):
            out[tensor_index(i,j,sites)]=A[i,j]
    return out

def unflatten(values,sites):
    d=1<<sites
    check(len(values)==d*d,'tensor length')
    return arb_mat(d,d,[values[tensor_index(i,j,sites)] for i in range(d) for j in range(d)])

def cross(M,cap,tol):
    """Midpoint full-pivot rank proposal. All cores are exact dyadics.

    This is not an error certificate. At each step choose a pivot from a
    point residual, use a normalized residual column and its pivot row.
    The resulting exact factors are tested later against the original H.
    """
    m,n=M.nrows(),M.ncols()
    check(m>0 and n>0 and cap>0,'positive cross dimensions')
    work=M.mid()
    columns=[];rows=[]
    for _ in range(min(cap,m,n)):
        values=work.entries()
        idx=max(range(len(values)),key=lambda j:abs(values[j]))
        pivot=values[idx]
        if abs(pivot)<=tol:break
        i,j=divmod(idx,n)
        c=[(work[k,j]/pivot).mid() for k in range(m)]
        c[i]=arb(1)
        r=[work[i,k].mid() for k in range(n)]
        columns.append(c);rows.append(r)
        work=(work-arb_mat(m,1,c)*arb_mat(1,n,r)).mid()
    if not rows:
        return arb_mat(m,1),arb_mat(1,n)
    rank=len(rows)
    return arb_mat(m,rank,[columns[j][i] for i in range(m) for j in range(rank)]),arb_mat(rank,n,[x for row in rows for x in row])

def tt(A,sites,cap,tol):
    values=flatten(A,sites)
    cores=[];r=1
    for site in range(sites-1):
        width=4**(sites-site-1)
        M=arb_mat(4*r,width,values)
        L,C=cross(M,cap,tol)
        new=L.ncols()
        check(C.nrows()==new and C.ncols()==width,'TT cut dimensions')
        cores.append((r,new,L));values=C.entries();r=new
    cores.append((r,1,arb_mat(4*r,1,values)))
    check(all(x.is_exact() for _,_,C in cores for x in C.entries()),'exact core entries')
    return cores

def contract(cores):
    """Interval enclosure of the exact product of exact dyadic TT cores."""
    prefix=arb_mat([[1]])
    for r,s,C in cores:
        check(prefix.ncols()==r and C.nrows()==4*r and C.ncols()==s,'TT contraction shape')
        rows=prefix.nrows()
        # For each physical index p multiply prefix by the r x s slice.
        # Interleaving p with the prefix row preserves lexicographic order.
        slices=[prefix*arb_mat(r,s,[C[4*i+p,j] for i in range(r) for j in range(s)]) for p in range(4)]
        prefix=arb_mat(rows*4,s,[slices[i%4][i//4,j] for i in range(rows*4) for j in range(s)])
    check(prefix.ncols()==1,'terminal rank')
    return prefix.entries()

def interval_gate(H,R):
    """Prove positivity for the actual exact TT candidate enclosed by R."""
    check(H.nrows()==H.ncols()==R.nrows()==R.ncols(),'square gate')
    d=H.nrows()
    G=R.transpose()*(H*R)
    for i in range(d):
        for j in range(i):G[i,j]=G[j,i]=G[i,j].intersection(G[j,i])
    E=arb_mat(d,d,[G[i,j]-int(i==j) for i in range(d) for j in range(d)])
    bound=max(sum((abs(E[i,j]).upper() for j in range(d)),arb(0)).upper() for i in range(d))
    margin=(1-bound).lower()
    frob=sum((abs(x).upper()**2 for x in R.entries()),arb(0)).upper()
    out={'certified':bool(margin>0),'residual_norm_upper_dyadic':dyadic(bound),
         'scaled_floor_lower_dyadic':dyadic(margin),'preconditioner_frobenius_squared_upper_dyadic':dyadic(frob)}
    if margin>0:
        check(frob>0,'positive preconditioner norm')
        out['absolute_floor_lower_dyadic']=dyadic((margin/frob).lower())
    return out

def compose(T,scale,leg,triangular):
    n=T.nrows();k=n-leg.nrows()
    check(k==RANK,'fixed moment block')
    # Structural mask is an exact operation, not interval truncation.
    # With mask, keep only upper triangular entries in the Legendre block.
    # This preserves the original triangular sparsity but is not claimed
    # to be an unmasked low-rank MPO.
    return arb_mat(n,n,[(arb(0) if triangular and i>j else
          (T[i,j] if i<k or j<k else leg[i-k,j-k]))*scale[j]
          for i in range(n) for j in range(n)])

def authenticate_tensor(path):
    raw=path.read_bytes()
    check(hashlib.sha256(raw).hexdigest()==SOURCE_T_SHA,'pinned V95T ZIP')
    with ZipFile(path) as z:
        names=z.namelist()
        check(len(set(names))==len(names) and set(names)=={'SHA256SUMS','tensor-experiment.json','replay.log'},'V95T members')
        data={n:z.read(n) for n in names}
    mf={}
    for line in data['SHA256SUMS'].decode('ascii').splitlines():
        h,n=line.split();n=n.removeprefix('./')
        check(n not in mf,'unique manifest name');mf[n]=h
    check(mf=={n:hashlib.sha256(v).hexdigest() for n,v in data.items() if n!='SHA256SUMS'},'V95T manifest')
    r=json.loads(data['tensor-experiment.json'])
    check(r['schema']=='NUMERIA.P93V95T.PAULI_EXPERIMENT.1' and r['both_tensor_certified'] is True
          and r['original_dimension']==76 and r['padded_dimension']==128,'V95T context')
    for p in r['parities']:
        check(p['dense_baseline']['certified'] and p['tensor_candidates'][-1]['certified']
          and p['tensor_candidates'][-1]['retained_nonzero_terms']==16257,'V95T full support')
    return mf,r

def save_cores(cores):
    return [{'left_rank':r,'right_rank':s,'entries_dyadic':[dyadic(x) for x in C.entries()]} for r,s,C in cores]

def experiment(H):
    n=H.nrows()
    check(n==N+RANK,'fixed head size')
    L,sc,obstruction=_point_factor(H,arb(0))
    check(obstruction is None,'dense point LDL proposal')
    T=L.transpose().inv().mid()
    baseline=exact_gate(H,arb_mat(n,n,[(T[i,j]*sc[j]).mid() for i in range(n) for j in range(n)]))
    check(baseline['certified'],'dense baseline')
    leg=arb_mat(N,N,[T[i,j] for i in range(RANK,n) for j in range(RANK,n)])
    fixed_count=sum(not T[i,j].is_zero() for i in range(n) for j in range(n) if i<RANK or j<RANK)
    dense_count=sum(not x.is_zero() for x in T.entries())+n
    rows=[];saved={}
    for cap in CAPS:
        t=time.monotonic()
        cores=tt(leg,6,cap,arb((1,-600)))
        leg0=unflatten(contract(cores),6)
        ranks=[1]+[s for _,s,_ in cores]
        total=sum(C.nrows()*C.ncols() for _,_,C in cores)
        nonzero=sum(not x.is_zero() for _,_,C in cores for x in C.entries())
        # Count all core slots, not merely nonzeros, for a conservative
        # nominal storage comparison with the unpadded triangular baseline.
        nominal=total+fixed_count+n
        plain=interval_gate(H,compose(T,sc,leg0,False))
        masked=interval_gate(H,compose(T,sc,leg0,True))
        row={'rank_cap':cap,'tt_ranks':ranks,'core_slots':total,'core_nonzeros':nonzero,
             'fixed_block_nonzeros':fixed_count,'column_scales':n,
             'nominal_total_scalars':nominal,'dense_triangular_scalars':dense_count,
             'nominal_storage_improves':nominal<dense_count,
             'unmasked':plain,'masked':masked,'diagnostic_seconds':time.monotonic()-t}
        rows.append(row)
        print(json.dumps({'cap':cap,'ranks':ranks,'slots':total,'nominal_total':nominal,'dense':dense_count,
             'unmasked':plain['certified'],'masked':masked['certified'],
             'residual_unmasked_upper':float(arb((int(plain['residual_norm_upper_dyadic'][0]),plain['residual_norm_upper_dyadic'][1]))),
             'residual_masked_upper':float(arb((int(masked['residual_norm_upper_dyadic'][0]),masked['residual_norm_upper_dyadic'][1])))}),flush=True)
        if (plain['certified'] or masked['certified']) and not saved:
            saved={'rank_cap':cap,'cores':save_cores(cores),'column_scales_dyadic':[dyadic(x) for x in sc],
              'fixed_entries_dyadic':[[i,j,dyadic(T[i,j])] for i in range(n) for j in range(n)
                       if (i<RANK or j<RANK) and not T[i,j].is_zero()],
              'unmasked_certified':plain['certified'],'masked_certified':masked['certified']}
        if plain['certified'] and nominal<dense_count:break
    return baseline,rows,saved

def run(archive,tensor,out):
    out.mkdir(parents=True,exist_ok=True)
    head,mf=authenticate(archive);tm,tr=authenticate_tensor(tensor)
    records=[]
    with ctx.workprec(BITS):
        for p in head['parities']:
            H=arb_mat([[enclosure(v) for v in row] for row in p['head_lower_intervals']])
            ids=list(range(64,76))+list(range(64))
            H=arb_mat(76,76,[H[i,j] for i in ids for j in ids])
            hist=certify_by_congruence(H,[76],F(0),absolute_bound=True)
            check(hist['status']=='certified','historical head replay')
            print('parity',p['parity'],flush=True)
            baseline,rows,saved=experiment(H)
            records.append({'parity':p['parity'],'historical':hist,'dense_baseline':baseline,
                 'trials':rows,'first_certified_candidate':saved,
                 'unmasked_storage_gain_certified':any(r['unmasked']['certified'] and r['nominal_storage_improves'] for r in rows),
                 'masked_storage_gain_certified':any(r['masked']['certified'] and r['nominal_storage_improves'] for r in rows)})
    result={'schema':'NUMERIA.P93V95T2.BLOCK_TT.1','v94_manifest':mf,'v95t_manifest':tm,
            'working_bits':BITS,'parities':records,
            'both_unmasked_nominal_storage_gain_certified':all(r['unmasked_storage_gain_certified'] for r in records),
            'actual_runtime_or_memory_gain_measured':False,'new_head_assembled':False,'pilot200_certified':False,
            'crossing_certified':False,'global_riemann_hypothesis_certified':False}
    (out/'tt-experiment.json').write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--archive',type=Path,required=True)
    p.add_argument('--tensor',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();run(a.archive,a.tensor,a.out)
