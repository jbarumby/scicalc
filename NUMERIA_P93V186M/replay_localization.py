"""Source-pinned replay; all checks explicit in Python -O."""
import sys,json,hashlib
from pathlib import Path
from fractions import Fraction as F
from zipfile import ZipFile
from math import lcm
from flint import arb,ctx
import numpy as np
from NUMERIA_P93V86 import replay as V86
from NUMERIA_P93V87 import localization as L, refine as RF, moment_budget as MB
from NUMERIA_P93V87.provenance import verify_table
def need(c,msg):
    if not c:raise ArithmeticError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def write(p,d):Path(p).write_text(json.dumps(d,sort_keys=True,indent=2)+'\n')
def main():
    sys.set_int_max_str_digits(0)
    mode=sys.argv[1]
    out=Path('audit-results');out.mkdir(exist_ok=True)
    raw=Path('NUMERIA_P93V87/evidence/v86-table.zip').read_bytes()
    need(sha(raw)=='2e117f8bd71205c6a3d875497f34465630034f918aa5a7031ca0de5a97185553','V86 ZIP')
    from io import BytesIO
    with ZipFile(BytesIO(raw)) as z:
        need(len(z.namelist())==3,'ZIP members')
        files={n:z.read(n) for n in z.namelist()}
    spectral,structure=verify_table(files)
    for n in ('deficit12.csv','spectral.json'): (out/n).write_bytes(files[n])
    table=out/'deficit12.csv';cert=out/'spectral.json'
    if mode=='spectral':
        rec=V86.run(table,128)
        need(rec==spectral,'full V86 exact replay')
        write(out/'spectral-replay.json',rec)
        print('Full V86 replay exactly equals archived record',flush=True)
    elif mode=='localization':
        old=json.loads(Path('NUMERIA_P93V87/localization.json').read_text())
        # Independent evaluation of weighted Schur rows, using the historical directed cross matrix.
        original=L.exact_schur
        records=[]
        def audit_rows(matrix,diagonals,factors,weights):
            n=len(diagonals);need(n==5154 and matrix.shape==(n,n),'ordinary geometry')
            need(np.all(matrix>=0) and np.array_equal(matrix,matrix.T) and np.all(np.diag(matrix)==0),'cross symmetry')
            need(all(type(k)==int and k>1 for k in factors) and min(weights)>0,'positive weights')
            den=lcm(*(k-1 for k in factors))
            v=np.array([int(w)*k*(den//(k-1)) for w,k in zip(weights,factors,strict=True)],dtype=object)
            cap=F(0);worst=-1;rows=[]
            for i in range(n):
                num=int(matrix[i].astype(object)@v)
                x=F(diagonals[i])*F(factors[i],factors[i]-1)+F(num,den*int(weights[i])*L.CROSS_SCALE)/L.PI_LO
                rows.append(str(x))
                if x>cap:cap=x;worst=i
            records.append({'cap_exact':str(cap),'worst_row':worst,'rows':rows,'count':n})
            return cap,worst
        L.exact_schur=audit_rows
        result=L.run(table,cert,old)
        need(result==old,'V87 replay equality')
        need(len(records)==2 and all(x['count']==5154 for x in records),'both Schur records')
        write(out/'localization-replay.json',result)
        write(out/'schur-rows.json',{'records':records,'source_commit':'f0be347e9bf33ce37e1e094308253d61df189557','scope':'historical phase and local LDL replay; independent rational weighted row evaluation'})
        print('V87 all local caps and 10308 Schur rows replayed',flush=True)
    elif mode=='refinement':
        rec=RF.replay()
        need(rec==json.loads(Path('NUMERIA_P93V87/refine.json').read_text()),'V87 refined blocks equality')
        m=MB.replay()
        need(m==json.loads(Path('NUMERIA_P93V87/moment_budget.json').read_text()),'moment budget equality')
        write(out/'refine-replay.json',rec);write(out/'moment-budget-replay.json',m)
        print('Three fine blocks and moment budget exactly replayed',flush=True)
    else:raise ValueError(mode)
    write(out/'status.json',{'mode':mode,'table_sha256':sha(files['deficit12.csv']),'structure':structure,'historical_source_replay':True,'head650_release':False,'crossing_certified':False,'RH_certified':False})
if __name__=='__main__':main()
