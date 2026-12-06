"""Authenticate V90 and distinguish scalar loss and interval uncertainty."""
import json,hashlib,sys
from fractions import Fraction as F
from pathlib import Path
from zipfile import ZipFile
from flint import arb,arb_mat,ctx
from NUMERIA_P93V89.provenance import enclosure
from NUMERIA_P93V89.basis import decode,ball
from NUMERIA_P93V40.precondition import certify_by_congruence
from NUMERIA_P93V40.transfer import dyadic

SHA='eff01a6e5cbce9ddeb3b3edfec02ab764a6680339a1865c19ba1e0e83517770d'
def require(x,m):
    if not x:raise ArithmeticError(m)
def audit(path):
    raw=Path(path).read_bytes()
    require(hashlib.sha256(raw).hexdigest()==SHA,'pinned V90 ZIP')
    with ZipFile(path) as z:
        require(sorted(z.namelist())==['SHA256SUMS','joint-schur.json','ordinary-signed.json','replay.log'],'ZIP member identity')
        data={k:z.read(k) for k in z.namelist()}
    manifest={}
    for row in data['SHA256SUMS'].decode('ascii').splitlines():
        h,p=row.split();p=p.removeprefix('./')
        require(p not in manifest,'duplicate manifest')
        manifest[p]=h
    require(manifest=={p:hashlib.sha256(v).hexdigest() for p,v in data.items() if p!='SHA256SUMS'},'full manifest')
    head=json.loads(data['joint-schur.json']);ordinary=json.loads(data['ordinary-signed.json'])
    require(head['schema']=='NUMERIA.P93V90.SMALL_JOINT_SCHUR.1' and head['ordinary_signed_sha256']==manifest['ordinary-signed.json']
            and head['legendre_modes']==64 and head['moment_rank']==12 and ordinary['all_ordinary_cells']==36990,'V90 context')
    rows=[]
    with ctx.workprec(768):
        for p in head['parities']:
            H=arb_mat([[enclosure(x) for x in line] for line in p['head_lower_intervals']])
            loss=decode(p['lower_form_loss_upper_dyadic'])
            require(loss>0,'positive debit')
            for n in (4,8,16,32,64):
                # Put the moment block first: joint congruence without an interval inverse.
                ids=list(range(64,76))+list(range(n))
                A=arb_mat(len(ids),len(ids),[H[i,j] for i in ids for j in ids])
                proof=certify_by_congruence(A,[len(ids)],F(0),absolute_bound=True)
                mid=A.mid()
                # These are diagnostic counterfactual matrices ONLY. Restoring loss
                # or removing radii does not yield a certificate of the sufficient head.
                restored=arb_mat(mid)
                for i in range(len(ids)):restored[i,i]+=ball(loss)
                center=certify_by_congruence(mid,[len(ids)],F(0),absolute_bound=True)
                unshift=certify_by_congruence(restored,[len(ids)],F(0),absolute_bound=True)
                row={'parity':p['parity'],'legendre_modes':n,'joint_directed_gate':proof,
                     'midpoint_diagnostic':center['status'],'midpoint_without_scalar_loss_diagnostic':unshift['status'],
                     'max_entry_radius_upper_dyadic':dyadic(max(x.rad() for x in A.entries()).upper()),
                     'scalar_loss_exact':str(loss)}
                rows.append(row)
                print(json.dumps({'p':p['parity'],'n':n,'directed':proof['status'],'midpoint':center['status'],'midpoint_unshifted':unshift['status']}),flush=True)
    return {'schema':'NUMERIA.P93V91.V90_DIAGNOSIS.1','source_zip_sha256':SHA,'manifest':manifest,
            'rows':rows,'crossing_certified':False}
if __name__=='__main__':
    r=audit(sys.argv[1]);Path(sys.argv[2]).write_text(json.dumps(r,indent=2)+'\n')
