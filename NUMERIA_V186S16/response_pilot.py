"""S15: final-band trace and enlarged response pilot. No crossing claim."""
import argparse, gzip, json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
from flint import acb, arb, arb_mat, ctx
from NUMERIA_P93V185B import recompute_increment as h
from NUMERIA_P93V186 import run_batch as r
from NUMERIA_P93V185G.bound_rule import bound_nodes, RULE_SHA
from NUMERIA_P93V88.gram import matrix_bounds
from NUMERIA_P93V40.bessel_energy import bessels_at_point

CAND='fcbd11caa46ecda028944f2477325593722317989c279134a204793f1d7f7d40'
ZIP='1c766657ad1b5946232969fdc7528e8e302271a8d0c3893fe84e5be1cc03cc35'
JOINT='79305a3f26ce86e22ea7debce0942b078908d32819b4b0d6a875dd914bdc9ec4'
PREP='1f29c3325414be649e88c8eec36b45cab442a7b1a3124b9163827d99af1e4f82'
N=3600
def need(ok,msg):
    if not ok: raise ArithmeticError(msg)
def digest(b):return sha256(b).hexdigest()
def write(path,obj):
    path.write_text(json.dumps(obj,sort_keys=True,indent=2)+'\n')
def read_factor(path):
    need(digest(path.read_bytes())==ZIP,'candidate transport')
    with ZipFile(path) as z:
        need(len(set(z.namelist()))==len(z.namelist()),'duplicate ZIP members')
        raw=z.read('v108-reusable-congruence.json.gz')
    need(digest(raw)==CAND,'factor member')
    d=h.parse(gzip.decompress(raw))
    need(d['schema']=='NUMERIA.P93V112.V108_REUSABLE_CONGRUENCE.1' and d['source_joint_sha256']==JOINT and d['source_prepared_sha256']==PREP and d['precision_bits']==768,'factor context')
    out=[]
    for p,rec in enumerate(d['parities']):
        need(rec['parity']==p and rec['dimension']==612,'factor dimensions')
        data=rec['R_upper_triangular_exact_dyadic'];need(len(data)==612*613//2,'triangular length')
        R=arb_mat(612,612);k=0
        for i in range(612):
            for j in range(i,612):
                m,e=data[k];k+=1
                need(type(m) is str and type(e) is int,'dyadic encoding')
                R[i,j]=arb((int(m),e))
            need(not R[i,i].contains(0),'factor diagonal')
        out.append(R)
    need(len(out)==2,'parities')
    return out

def setup(prepared):
    width,points,w,errors,inverse,geometry=h.basis_records(prepared)
    a=h.ball(width);pi=arb.pi()
    new_norm,atoms,j,stats=h.samples(a,points,w,errors,inverse,geometry)
    old_norm=[(-1)**(n//2)*(2*a*(2*n+1)/pi).sqrt() for n in range(1200)]
    source_errors=[arb(0,(h.ball(e)*(2*a/pi).sqrt()).upper()) for e in errors]
    basis=(pi,r.common_moments(points,atoms,w),source_errors,inverse,old_norm,new_norm,j)
    nodes,report=bound_nodes()
    need(report['GL144_source_binding'] is True and len(nodes)==144 and all(g>0 for _,g in nodes),'GL binding')
    beta=h.historical_beta(replay_source=True)
    betas=[F(x['beta_exact']) for x in beta['bands']]
    return a,points,w,errors,inverse,j,basis,nodes,betas

def trace(args):
    R=read_factor(args.factor)
    a,points,w,errors,inverse,j,basis,nodes,betas=setup(args.prepared)
    grid=r.panel_schedule();ids=sorted(map(int,args.panels.split(',')))
    need(ids and len(set(ids))==len(ids) and all(332<=i<=348 for i in ids),'last band only')
    results=[]
    for i in ids:
        l,u,k=grid[i];need(k==6 and l>=4250 and u<=4500,'band')
        mid,half=h.ball((l+u)/2),h.ball((u-l)/2)
        rows=[[],[]];weights=[];spots=0
        for q,(x,g) in enumerate(nodes):
            t=mid+half*x;wg=half*g;need(wg>0,'positive weight');weights.append(wg)
            v,old,detail=r.moment_responses(a,t,basis,r.HISTORICAL_EVALUATOR,details=q in (0,47,95,143))
            if detail is not None:
                # Independent cylindrical spot check for the recurrence; the
                # reciprocal moment kernel was independently audited in V186.
                r.cylindrical_spot(detail);spots+=1
            for p in (0,1):rows[p].extend(old[p])
        need(sum(weights,arb(0)).contains(h.ball(u-l)),'panel mass')
        bounds=[]
        for p in (0,1):
            A=arb_mat(144,612,rows[p]);B=A*R[p]
            tr=arb(0)
            for q in range(144):
                tr+=weights[q]*sum((abs(B[q,k]).upper()**2 for k in range(612)),arb(0))
            need(tr.is_finite() and tr.upper()>=0,'finite nonnegative trace upper')
            # upper endpoint recorded exactly; no rounding to float
            bounds.append(h.dyadic(tr.upper()))
        results.append({'panel':i,'range':[str(l),str(u)],'nodes':144,'trace_upper_dyadic':bounds,'cylindrical_spot_checks':spots})
        print('last-band trace panel',i,flush=True)
    write(args.out/'trace.json',{'schema':'NUMERIA.V186S15.LAST_BAND_TRACE.1','panels':results,'factor_sha256':CAND,'rule_sha256':RULE_SHA,'gram_sha256':h.GRAM_SHA,'source_nodes_sha256':h.NODES_SHA,'bits':768,'scope':'A0 R only; add 250 for all projected new Legendre modes','last_band_certified':False,'RH_certified':False})

def pilot(args):
    a,points,w,errors,inverse,j,basis,nodes,betas=setup(args.prepared)
    pi=arb.pi();rank=12;dim=N-600
    norm=[(-1)**(n//2)*(2*a*(2*n+1)/pi).sqrt() for n in range(2*N)]
    # Reuse only the completed geometry checkpoint, not the failed response run.
    raw=args.geometry.read_bytes()
    need(len(raw)==36532331 and digest(raw)=='86c2424511cb0d462dee7273ed85760255643db13aad1985132ec19009a4806a','geometry ZIP identity')
    with ZipFile(args.geometry) as z:
        need(z.namelist()==['J3600.json'],'geometry ZIP membership')
        payload=z.read('J3600.json')
    need(digest(payload)=='38cf8e9e007a13427b3d0f8173b15a000ee8f0817d8df4225a097889f4691c82','geometry member identity')
    rec=h.parse(payload)
    need(rec['schema']=='NUMERIA.V186S15.J3600.1' and rec['N']==N and rec['dimension']==dim and rec['rank']==rank and rec['gram_sha256']==h.GRAM_SHA and rec['source_nodes_sha256']==h.NODES_SHA and rec['operator_certified'] is False,'geometry context')
    def iv(row):
        (m,e),(n,f)=row
        a,b=arb((int(m),e)),arb((int(n),f))
        need(a.is_exact() and b.is_exact() and a<=b,'ordered exact geometry endpoints')
        return a.union(b)
    J=[]
    need(len(rec['J'])==2,'geometry parities')
    for p,rows0 in enumerate(rec['J']):
        need(len(rows0)==dim and all(len(row)==rank for row in rows0),'geometry dimensions')
        q=arb_mat([[iv(x) for x in row] for row in rows0])
        need(all(q[k,i].overlaps(j[p][k,i]) for k in range(50) for i in range(rank)),'old J50 mismatch')
        J.append(q)
    print('Authenticated geometry checkpoint reused; 1200 J prefix checks passed',flush=True)
    grid=r.panel_schedule();rows=[]
    freq=[(arb(q).log(),2*arb(p).log()/arb(q).sqrt()) for q,p in h.PRIMES]
    for i in (110,145,220,348):
        l,u,k=grid[i];mid,half=h.ball((l+u)/2),h.ball((u-l)/2)
        for idx in (0,47,95,143):
            x,g=nodes[idx];t=mid+half*x;arg=a*t;bs=bessels_at_point(arg.mid(),2*N-1);er=arb(0,(arg.rad()/2).upper())
            def evaluator(xx):
                need(xx.lower()==arg.lower() and xx.upper()==arg.upper(),'argument binding')
                return bs,er
            oldv,old,detail=r.moment_responses(a,t,basis,evaluator,details=True)
            # Check selected new degree independently at higher precision.
            for bits in (3072,6144,8192):
                with ctx.workprec(bits):
                    z=arg.mid();n=7199
                    spot=(arb.pi()/(2*z)).sqrt()*z.bessel_j(arb(n)+arb(1)/2)
                    good=spot.is_finite() and spot.rad()<arb((1,-720))
                    if good:
                        need((spot+er).overlaps(bs[n]+er),'degree 7199 cylindrical disagreement')
                if good:break
            need(good,'degree 7199 cylindrical precision exhausted')
            vals=[]
            for p in (0,1):
                moment=arb_mat(rank,1,old[p][-rank:]);proj=J[p]*moment
                v=[norm[n]*(bs[n]+er)-proj[k,0] for k,n in enumerate(range(1200+p,2*N,2))]
                need(all(v[k].overlaps(oldv[p][k]) for k in range(50)),'V650 prefix mismatch')
                vals.append(matrix_bounds(arb_mat(1,612+dim,old[p]+v))[0])
            symbol=acb(arb(1)/4,t/2).digamma().real-pi.log()-2-h.ball(betas[k])
            symbol-=sum((c*(f*t).cos() for f,c in freq),arb(0))
            need(abs(symbol)<22,'symbol cap')
            rows.append({'panel':i,'node':idx,'band':k,'weight':matrix_bounds(arb_mat(1,1,[half*g]))[0][0],'symbol':matrix_bounds(arb_mat(1,1,[symbol]))[0][0],'response':vals})
        print('response pilot panel',i,flush=True)
    write(args.out/'pilot.json',{'schema':'NUMERIA.V186S15.RESPONSE_PILOT.1','N':N,'dimension':612+dim,'bits':768,'rule_sha256':RULE_SHA,'gram_sha256':h.GRAM_SHA,'rows':rows,'geometry_member_sha256':'38cf8e9e007a13427b3d0f8173b15a000ee8f0817d8df4225a097889f4691c82','full_quadrature':False,'operator_certified':False,'RH_certified':False})

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--mode',choices=['trace','pilot'],required=True);p.add_argument('--prepared',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--factor',type=Path);p.add_argument('--panels');p.add_argument('--geometry',type=Path)
    args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    with ctx.workprec(768):
        (trace if args.mode=='trace' else pilot)(args)
