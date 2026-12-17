"""Directed two-level test for an assembled K400, with optional rank debit."""
from argparse import ArgumentParser
import gzip
import json
from pathlib import Path

from flint import arb, arb_mat, ctx

from .aggregate_results import decode_dyadic, digest, need, parse

SCHEMA = 'NUMERIA.V186S27C.TRIANGULAR.1'


def eye(n):
    out=arb_mat(n,n)
    for i in range(n):
        out[i,i]=1
    return out


def dyadic_string(x):
    a,b=x.man_exp()
    return [str(a),int(b)]


def interval(cell):
    need(isinstance(cell,list) and len(cell)==2,'two dyadic endpoints')
    lo,hi=map(decode_dyadic,cell)
    need(lo<=hi,'reversed enclosure')
    return lo.union(hi)


def matrix(rows,n,m,decoder=interval):
    need(len(rows)==n and all(len(row)==m for row in rows),'matrix size')
    return arb_mat(n,m,[decoder(x) for row in rows for x in row])


def symmetric(a):
    need(a.nrows()==a.ncols(),'symmetric matrix size')
    for i in range(a.nrows()):
        need(a[i,i].is_finite(),'nonfinite diagonal')
        for j in range(i):
            x,y=a[i,j],a[j,i]
            need(x.is_finite() and y.is_finite() and x.overlaps(y),'disjoint symmetric recints')
            a[i,j]=a[j,i]=x.intersection(y)
    return a


def sub(a,i0,i1,j0,j1):
    return arb_mat(i1-i0,j1-j0,[a[i,j] for i in range(i0,i1) for j in range(j0,j1)])


def witness(raw,expected_sha,n):
    need(digest(raw)==expected_sha,'triangular witness SHA-256 mismatch')
    d=parse(raw)
    need(d['schema']==SCHEMA and d['orientation'] in ('lower','upper'),'witness schema')
    want_lower=d['orientation']=='lower'
    W=matrix(d['rows'],n,n,decode_dyadic)
    for i in range(n):
        need(not W[i,i].is_zero(),'singular triangular witness')
        for j in range(i):
            need((W[j,i] if want_lower else W[i,j]).is_zero(),'nontriangular witness')
    return W


def gershgorin(a):
    n=a.nrows()
    return min((a[i,i]-sum((a[i,j].abs_upper() for j in range(n) if i!=j),arb(0))).lower()
               for i in range(n))


def positivity(a):
    """Gershgorin floor or a strict interval LDL positivity test."""
    g=gershgorin(a)
    if g>0:
        return {'positive':True,'method':'gershgorin','spectral_floor_dyadic':dyadic_string(g)}
    n=a.nrows()
    work=[[a[i,j] for j in range(i+1)] for i in range(n)]
    pivots=[]
    for i in range(n):
        d=work[i][i]
        if not d.is_finite() or not d>0:
            return {'positive':False,'method':'interval_ldl','inconclusive_pivot':i,
                    'blocked_pivot_interval':[dyadic_string(d.lower()),dyadic_string(d.upper())] if d.is_finite() else None}
        pivots.append(d.lower())
        reciprocal=1/d
        for j in range(i+1,n):
            coefficient=work[j][i]*reciprocal
            if coefficient.is_zero():
                continue
            for k in range(i+1,j+1):
                work[j][k]-=coefficient*work[k][i]
    return {'positive':True,'method':'interval_ldl','min_pivot_diagnostic_dyadic':dyadic_string(min(pivots))}


def two_level(K,W,V=None):
    """Return a sufficient lower Schur enclosure after revalidating this prefix."""
    m=W.nrows()
    n=K.nrows()
    need(0<m<n and K.ncols()==n and W.ncols()==m,'Schur cut')
    K=symmetric(K)
    A=symmetric(W.transpose()*sub(K,0,m,0,m)*W)
    a=gershgorin(A)
    if not a>0:
        return {'positive':False,'reason':'current_head_floor_inconclusive','head_lower_dyadic':dyadic_string(a)},None
    C=W.transpose()*sub(K,0,m,m,n)
    D=sub(K,m,n,m,n)
    try:
        proposal=arb_mat(A.mid()).solve(arb_mat(C.mid()))
        X=arb_mat(m,n-m,[x.mid() for x in proposal.entries()])
    except (ValueError,ZeroDivisionError):
        X=arb_mat(m,n-m)
    need(all(x.is_finite() and x.is_exact() for x in X.entries()),'point residual witness')
    Z=C-A*X
    K_lower=symmetric(D-X.transpose()*C-Z.transpose()*X-(Z.transpose()*Z)/a)
    if V is not None:
        need(V.nrows()==V.ncols()==n-m,'tail witness dimension')
        bound=symmetric(V.transpose()*K_lower*V)
    else:
        bound=K_lower
    return {'head_lower_dyadic':dyadic_string(a),'tail_dimension':n-m,**positivity(bound)},K_lower


def certify(K,W,V=None,U=None):
    original, lower=two_level(K,W,V)
    result={'baseline':original,'rank_reduction_applied':False}
    if U is not None and original['positive']:
        need(U.nrows()==K.nrows() and U.ncols()>0,'full-coordinate rank factor')
        candidate,_=two_level(K-U*U.transpose(),W,V)
        result['with_rank_debit']=candidate
        result['rank_reduction_applied']=candidate['positive']
    return result,lower


def read_pinned(path,expected):
    raw=path.read_bytes()
    need(digest(raw)==expected,f'{path.name} SHA-256 mismatch')
    return parse(gzip.decompress(raw) if path.suffix=='.gz' else raw)


def run(path,expected):
    config=read_pinned(path,expected)
    need(config['schema']=='NUMERIA.V186S27C.CERTIFICATION_INPUT.1','input schema')
    base=path.parent.resolve()

    def member(rel):
        child=(base/rel).resolve()
        need(child.is_relative_to(base) and not Path(rel).is_absolute(),'unsafe input member')
        return child

    receipt=read_pinned(member(config['discrete_receipt']),config['discrete_sha256'])
    need(receipt['schema']=='NUMERIA.V186S27C.RAW_SUM.1' and receipt['full_discrete_coverage'] is True
         and receipt['panel_count']==254 and receipt['missing_panels']==[],'complete discrete source required')
    sectors=config['parities']
    need([s['parity'] for s in sectors]==[0,1],'both parities in canonical order')
    out=[]
    with ctx.workprec(768):
        for s in sectors:
            K=read_pinned(member(s['K400']),s['K400_sha256'])
            need(K['schema']=='NUMERIA.V186S27C.SHIFTED_K400.1' and K['parity']==s['parity']
                 and K['raw_sum_sha256']==config['discrete_sha256'],'K400 identity')
            W=witness(member(s['W150']).read_bytes(),s['W150_sha256'],150)
            V=witness(member(s['W250']).read_bytes(),s['W250_sha256'],250) if 'W250' in s else None
            U=None
            if 'U' in s:
                data=read_pinned(member(s['U']),s['U_sha256'])
                need(data['parity']==s['parity'] and data['K400_sha256']==s['K400_sha256'],'rank factor binding')
                U=matrix(data['rows'],400,data['rank'],decode_dyadic)
            result,_=certify(matrix(K['rows'],400,400),W,V,U)
            out.append({'parity':s['parity'],'K400_sha256':s['K400_sha256'],'W150_sha256':s['W150_sha256'],**result})
    return {'schema':'NUMERIA.V186S27C.SCHUR.1','precision_bits':768,'input_sha256':expected,'parities':out,
            'block_positive_on_supplied_K400':all(x['baseline']['positive'] for x in out),
            'historical_K400_assembly_validated_by_this_test':False,
            'L2_certified':False,'L3_certified':False,'RH_certified':False}


if __name__=='__main__':
    cli=ArgumentParser(description=__doc__)
    cli.add_argument('input',type=Path)
    cli.add_argument('--sha256',required=True)
    cli.add_argument('--out',type=Path,required=True)
    args=cli.parse_args()
    args.out.write_text(json.dumps(run(args.input,args.sha256),sort_keys=True,indent=2)+'\n')
