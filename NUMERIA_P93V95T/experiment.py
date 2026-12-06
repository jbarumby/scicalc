"""Experimental exact real-Pauli compression, with independent Arb gates."""
import argparse,hashlib,json,time
from fractions import Fraction as F
from pathlib import Path
from zipfile import ZipFile
from flint import arb,arb_mat,ctx
from NUMERIA_P93V40.precondition import _point_factor,certify_by_congruence
from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V85.prime23 import check
from NUMERIA_P93V89.provenance import enclosure

SHA='2a24212b6816846bacc709fd28a1ea1703f5cd07f8918ee5a029d4f6ae2fcc8d'
BITS=768
Q=512
DIM=128
COUNTS=(128,256,512,1024,2048,4096,8192,16384)

def fwht(a):
    """Exact integer Walsh-Hadamard transform, inverse is self / length."""
    a=list(a);n=len(a)
    if n<1 or n&(n-1):raise ValueError('power-of-two length')
    h=1
    while h<n:
        for i in range(0,n,2*h):
            for j in range(i,i+h):
                x,y=a[j],a[j+h];a[j],a[j+h]=x+y,x-y
        h*=2
    return a

def pauli_coeff(A):
    """P_xz=X^x Z^z, real signed permutation; return d*c_xz."""
    d=len(A)
    check(d>0 and not d&(d-1) and all(len(row)==d for row in A),'square tensor size')
    return [fwht(A[j^x][j] for j in range(d)) for x in range(d)]

def reconstruct(C):
    d=len(C);A=[[0]*d for _ in range(d)]
    for x,row in enumerate(C):
        for j,val in enumerate(fwht(row)):
            A[j^x][j]=val
    return A # exactly d times original integer matrix for full support

def round_dyadic(x,q):
    check(x.is_exact(),'exact midpoint proposal')
    m,e=x.man_exp();m=int(m);e=int(e)+q
    if e>=0:return m<<e
    den=1<<(-e)
    # exact round-to-nearest, ties toward positive infinity
    return (2*m+den)//(2*den)

def padded(H):
    n=H.nrows()
    check(n==H.ncols() and n<=DIM,'padding dimensions')
    return arb_mat(DIM,DIM,[H[i,j] if i<n and j<n else arb(int(i==j))
                             for i in range(DIM) for j in range(DIM)])

def gate(H,R,pauli_residual=False):
    d=H.nrows()
    check(R.nrows()==R.ncols()==d and all(x.is_exact() for x in R.entries()),'exact square proposal')
    G=R.transpose()*(H*R)
    for i in range(d):
        for j in range(i):
            G[i,j]=G[j,i]=G[i,j].intersection(G[j,i])
    E=arb_mat(d,d,[G[i,j]-int(i==j) for i in range(d) for j in range(d)])
    bound=max(sum((abs(E[i,j]).upper() for j in range(d)),arb(0)).upper() for i in range(d))
    margin=(1-bound).lower()
    frob=sum((x*x for x in R.entries()),arb(0)).upper()
    result={'certified':bool(margin>0),'residual_row_norm_upper_dyadic':dyadic(bound),
            'congruence_margin_lower_dyadic':dyadic(margin),
            'R_frobenius_squared_upper_dyadic':dyadic(frob)}
    if margin>0:
        # G positive implies injective square R, hence invertible.
        result['absolute_floor_lower_dyadic']=dyadic((margin/frob).lower())
    if pauli_residual:
        # Alternative rigorous triangle bound: every real Pauli string
        # is orthogonal and has operator norm 1. Interval coefficients
        # enclose the exact expansion of each symmetric residual.
        total=arb(0)
        for x in range(d):
            for z,c in enumerate(fwht(E[j^x,j] for j in range(d))):
                total+=abs(c/d).upper()
        total=total.upper()
        result['residual_pauli_l1_upper_dyadic']=dyadic(total)
        result['pauli_l1_gate_certified']=bool(total<1)
    return result

def authenticate(path):
    check(hashlib.sha256(path.read_bytes()).hexdigest()==SHA,'pinned V94 ZIP')
    with ZipFile(path) as z:
        names=z.namelist();check(len(set(names))==len(names),'unique ZIP names')
        data={n:z.read(n) for n in names}
    mf={}
    for line in data['SHA256SUMS'].decode('ascii').splitlines():
        h,n=line.split();n=n.removeprefix('./')
        check(n not in mf,'unique manifest names');mf[n]=h
    check(mf=={n:hashlib.sha256(v).hexdigest() for n,v in data.items() if n!='SHA256SUMS'},'complete manifest')
    h=json.loads(data['joint-schur.json'])
    check(h['schema']=='NUMERIA.P93V94.DIRECTIONAL_JOINT.1' and h['modes']==64 and h['moment_rank']==12
          and h['bits']==BITS and h['all_small_prefixes_certified'] is True
          and h['ordinary_sha256']==mf['ordinary-signed.json'] and h['components_sha256']==mf['components.json']
          and h['v93b_handoff_sha256']==mf['handoff.json']
          and [p['parity'] for p in h['parities']]==[0,1],'V94 certified context')
    return h,mf

def experiment(H):
    d=H.nrows()
    start=time.monotonic()
    L,scale,obstruction=_point_factor(H,arb(0))
    check(obstruction is None and len(scale)==d,'midpoint LDL proposal')
    T=L.transpose().inv().mid()
    exact_R=arb_mat(d,d,[(T[i,j]*scale[j]).mid() for i in range(d) for j in range(d)])
    baseline=gate(H,exact_R,True)
    check(baseline['certified'],'dense baseline gate')
    baseline['diagnostic_seconds']=time.monotonic()-start
    # Keep column scale out of the tensor expansion, since its dynamic
    # range is huge. Quantize only the unscaled triangular inverse.
    A=[[round_dyadic(T[i,j],Q) for j in range(d)] for i in range(d)]
    C=pauli_coeff(A)
    check(reconstruct(C)==[[d*x for x in row] for row in A],'exact Pauli round trip')
    ranked=sorted(((abs(c),x,z) for x,row in enumerate(C) for z,c in enumerate(row) if c),
                  key=lambda r:(-r[0],r[1],r[2]))
    # Exact power-of-two denominator for the reconstructed coefficients.
    exponent=-(Q+d.bit_length()-1)
    results=[]
    for k in COUNTS:
        selected=ranked[:k];cut=[[0]*d for _ in range(d)]
        for _,x,z in selected:cut[x][z]=C[x][z]
        ints=reconstruct(cut)
        # Products of exact dyadics may round at workprec; use exact
        # midpoint as a new candidate, never assume equivalence to tensor.
        # Instead multiply exact mantissas/exponents and verify exactness.
        r=[]
        for i in range(d):
            for j in range(d):
                m,e=scale[j].man_exp()
                r.append(arb((ints[i][j]*int(m),exponent+int(e))))
        R=arb_mat(d,d,r)
        check(all(v.is_exact() for v in R.entries()),'exact tensor candidate')
        t=time.monotonic();proof=gate(H,R,pauli_residual=(k==COUNTS[-1]))
        proof.update({'requested_terms':k,'retained_nonzero_terms':len(selected),
                      'total_nonzero_terms':len(ranked),'dense_triangular_nonzeros':sum(x!=0 for row in A for x in row),
                      'diagnostic_seconds':time.monotonic()-t,
                      'omitted_coefficient_l1_exact_integer':str(sum(v for v,_,_ in ranked[k:])),
                      'coefficient_denominator_power_of_two':-exponent})
        results.append(proof)
        print(json.dumps({'terms':len(selected),'certified':proof['certified'],
                         'residual_norm_upper':float(arb((int(proof['residual_row_norm_upper_dyadic'][0]),proof['residual_row_norm_upper_dyadic'][1])))}),flush=True)
        if proof['certified']:
            # Save exact sparse coefficient list and column scales for the
            # first successful support (or full representation).
            proposal={'dimension':d,'quantization_bits':Q,'coefficient_exponent':exponent,
                      'terms':[[x,z,str(C[x][z])] for _,x,z in selected],
                      'column_scales_dyadic':[dyadic(v) for v in scale]}
            return baseline,results,proposal
    return baseline,results,None

def run(archive,out):
    out.mkdir(parents=True,exist_ok=True)
    head,mf=authenticate(archive);records=[]
    with ctx.workprec(BITS):
        for p in head['parities']:
            H=arb_mat([[enclosure(v) for v in row] for row in p['head_lower_intervals']])
            check(H.nrows()==H.ncols()==76,'archived matrix shape')
            ids=list(range(64,76))+list(range(64))
            H=arb_mat(76,76,[H[i,j] for i in ids for j in ids])
            historical=certify_by_congruence(H,[76],F(0),absolute_bound=True)
            check(historical['status']=='certified','archived 64+12 replay')
            baseline,rows,proposal=experiment(padded(H))
            record={'parity':p['parity'],'historical':historical,'dense_baseline':baseline,
                    'tensor_candidates':rows,'tensor_certified':proposal is not None,
                    'sparse_proposal':proposal}
            records.append(record)
    report={'schema':'NUMERIA.P93V95T.PAULI_EXPERIMENT.1','source_sha256':SHA,'source_manifest':mf,
          'working_bits':BITS,'original_dimension':76,'padded_dimension':DIM,'parities':records,
          'both_tensor_certified':all(r['tensor_certified'] for r in records),
          'memory_or_runtime_improvement_certified':False,'new_head_assembled':False,
          'pilot200_certified':False,'crossing_certified':False,'global_riemann_hypothesis_certified':False}
    (out/'tensor-experiment.json').write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();run(a.archive,a.out)
