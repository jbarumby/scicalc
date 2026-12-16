"""S25 full-panel incremental pilot, N=1000. Retains projected metric cross.
Output raw signed GL blocks only; no complete positivity claim."""
import argparse,gzip,json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
from codec import pack,unpack
from flint import acb,arb,arb_mat,ctx
from NUMERIA_P93V185B import recompute_increment as h
from NUMERIA_P93V186 import run_batch as r
from NUMERIA_P93V185G.bound_rule import bound_nodes,RULE_SHA
from NUMERIA_P93V88.gram import matrix_bounds
from NUMERIA_P93V40.bessel_energy import bessels_at_point

N=1000
OLD=762
NEW=250
GEOZIP='86c2424511cb0d462dee7273ed85760255643db13aad1985132ec19009a4806a'
GEO='38cf8e9e007a13427b3d0f8173b15a000ee8f0817d8df4225a097889f4691c82'
PILOTZIP='ddea116fe42db35660b3affe56ebe7d34808efe6fa0de179fa28ce0d95543af6'
PILOT='51cc6cd8e08670f9f946cd3eff7a79dfad921ea7e55c2cb98e25248c693116cd'
SOURCES={
110:(16626753597,'61c8cf2d032ef2bf7fb29d87e9514ba87cee8122d0f226466426631f6345df34',10118614),
145:(16638044183,'c30ad94b27192b9e62df4d315e906cd20220f68169244564412d82947ab6e8fe',7083069),
220:(16652654620,'690c7abe2d0639e63a45d12063ae8c9be857d7e7743accc27e7fd72f09755c8d',35395512),
348:(16929962392,'f6d945f85438adf6133aa417ac65d7ae4dcb8ab4264ef337f048377a02fd3356',14113503)}
PREV={110:[16937723362,"2671aed2c81dcde36852b78e272571cad7986550bd665488ea9d2b05e27e8af6",5675929],145:[16938318963,"7afb08bb55bb4ffa5ca1cf9fccddb74939c64651599661dc1b0d75cd7ec4a5a8",5610204],220:[16938318970,"097b32b2140f0fc87476ea4db695c345678bf57d8de0f9257637cd4047340b42",5612154],348:[16938408578,"abaa0032e30208840846e1e1a6b14d0a03dbf92a1de0caac450b6a0dd2b5bc70",5627272]}
LATEST={110:[16941959708,"539b888e9edff3a096e9637490bb3366b26511466d0d742b03078066f6eacae3",18872679],145:[16944645269,"2fd57b20d68daca2abed7ac36c0d90d984037c198de7cec4503eac760944aa3c",18668610],220:[16941714584,"59b36adb8c1de1fc5565770778c524eac4d263738e9b738df9d7ab59d553ac03",18682189],348:[16944450085,"d5b95eb9613cbb9fb0446dd51245864e61903848b106d303719b3feae3515eb4",18729188]}
SPOTS=(0,47,95,143)
def need(x,msg):
    if not x:raise ArithmeticError(msg)
def digest(b):return sha256(b).hexdigest()
def zip_pin(path,pin,size):
    raw=path.read_bytes()
    need(len(raw)==size and digest(raw)==pin,'transport: '+str(path))
    z=ZipFile(path);need(len(z.namelist())==len(set(z.namelist())),'unique members')
    return z
def singleton(path,pin,size,name,member):
    with zip_pin(path,pin,size) as z:
        need(z.namelist()==[name],'singleton membership')
        b=z.read(name)
    need(digest(b)==member,'member pin')
    return h.parse(b)
def iv(v):
    (m,e),(n,f)=v
    need(type(m) is str and type(n) is str and type(e) is int and type(f) is int,'dyadic encoding')
    a,b=arb((int(m),e)),arb((int(n),f))
    need(a.is_exact() and b.is_exact() and a<=b,'ordered exact endpoints')
    return a.union(b)
def mat(v,n,m):
    need(len(v)==n and all(len(x)==m for x in v),'matrix shape')
    return arb_mat([[iv(x) for x in row] for row in v])
def compare(A,B,tag):
    need(A.nrows()==B.nrows() and A.ncols()==B.ncols(),'comparison shape')
    need(all(x.overlaps(y) for x,y in zip(A.entries(),B.entries(),strict=True)),tag)
    return A.nrows()*A.ncols()
def sym(A):
    for i in range(A.nrows()):
        for j in range(i):
            x=A[i,j].intersection(A[j,i]);need(x.is_finite(),'symmetric intersection')
            A[i,j]=A[j,i]=x
    return A
def block(A,i0,i1,j0,j1):
    return arb_mat(i1-i0,j1-j0,[A[i,j] for i in range(i0,i1) for j in range(j0,j1)])
def old_panel(path,index,l,u,beta):
    aid,pin,size=SOURCES[index]
    with zip_pin(path,pin,size) as z:
        stem=f'panel-{index:03d}';raw=z.read(stem+'.json.gz')
        need(digest(raw)==z.read(stem+'.sha256').decode().strip(),'old panel member hash')
        d=h.parse(gzip.decompress(raw))
        report=h.parse(z.read('GL144-binding.json')) if 'GL144-binding.json' in z.namelist() else h.parse(z.read('measurements.json'))['GL_rule_replay']
    need(report['GL144_source_binding'] is True and report['rule_document_sha256']==RULE_SHA and report['moments_checked']==288 and report['root_count']==144 and report['panel_count']==349,'old rule context')
    c=d['context']
    need(c['panel']==index and c['interval']==[str(l),str(u)] and F(c['beta_exact'])==beta and c['bits']==768 and c['node_indices']==list(range(144)) and c['backend']=='cylindrical' and c['factor_sha256'] is None,'old panel context')
    need(c['gram_sha256']==h.GRAM_SHA and c['source_nodes_sha256']==h.NODES_SHA and c['response_sha256']==h.J_SHA and c['rule_source_compatible'] is True and c.get('source_rule_sha256',RULE_SHA)==RULE_SHA,'old source context')
    need(d['full_panel'] is True and d['C']==[] and d['archive_containment_verified'] is False,'old raw flags')
    need(len(d['B'])==len(d['D'])==2,'old parities')
    return [mat(x,612,50) for x in d['B']],[mat(x,50,50) for x in d['D']],digest(raw)

def previous_panel(path,index,l,u,beta,oldpin):
    aid,pin,size=PREV[index]
    with zip_pin(path,pin,size) as z:
        stem=f'panel-{index:03d}-675';raw=z.read(stem+'.json.gz')
        need(digest(raw)==z.read(stem+'.sha256').decode().strip(),'previous panel member hash')
        d=h.parse(gzip.decompress(raw))
    need(d['schema']=='NUMERIA.V186S17.RAW_PANEL675.1' and d['N']==675 and d['old_dimension']==662 and d['new_dimension']==25 and d['bits']==768 and d['panel']==index and d['interval']==[str(l),str(u)] and F(d['beta_exact'])==beta and d['nodes']==list(range(144)),'previous panel context')
    need(d['geometry_member_sha256']==GEO and d['pilot_member_sha256']==PILOT and d['gram_sha256']==h.GRAM_SHA and d['source_nodes_sha256']==h.NODES_SHA and d['old_member_sha256']==oldpin and d['old_artifact_id']==SOURCES[index][0] and d['old_transport_sha256']==SOURCES[index][1],'previous source context')
    need(d['rule']['GL144_source_binding'] is True and d['rule']['rule_document_sha256']==RULE_SHA and d['full_panel'] is True and d['full_quadrature'] is False and d['operator_certified'] is False and d['factor_sha256'] is None,'previous flags')
    need(len(d['B'])==len(d['D'])==2,'previous parities')
    return [mat(x,662,25) for x in d['B']],[mat(x,25,25) for x in d['D']],digest(raw)

def latest_panel(path,index,l,u,beta,oldpin,prevpin):
    aid,pin,size=LATEST[index]
    with zip_pin(path,pin,size) as z:
        stem=f'panel-{index:03d}-750';raw=z.read(stem+'.json.gz')
        need(digest(raw)==z.read(stem+'.sha256').decode().strip(),'latest member hash')
        d=h.parse(gzip.decompress(raw))
    need(d['schema']=='NUMERIA.V186S21.RAW_PANEL750.1' and d['N']==750 and d['old_dimension']==687 and d['new_dimension']==75 and d['bits']==768 and d['panel']==index and d['interval']==[str(l),str(u)] and F(d['beta_exact'])==beta and d['nodes']==list(range(144)),'N750 context')
    need(d['geometry_member_sha256']==GEO and d['pilot_member_sha256']==PILOT and d['gram_sha256']==h.GRAM_SHA and d['source_nodes_sha256']==h.NODES_SHA,'N750 geometry')
    need(d['old_member_sha256']==oldpin and d['old_artifact_id']==SOURCES[index][0] and d['old_transport_sha256']==SOURCES[index][1] and d['previous_member_sha256']==prevpin and d['previous_artifact_id']==PREV[index][0] and d['previous_transport_sha256']==PREV[index][1],'N750 source chain')
    need(d['rule']['GL144_source_binding'] is True and d['rule']['rule_document_sha256']==RULE_SHA and d['full_panel'] is True and d['full_quadrature'] is False and d['operator_certified'] is False and d['factor_sha256'] is None,'N750 flags')
    need(len(d['B'])==len(d['D'])==2,'N750 parities')
    return [mat(x,687,75) for x in d['B']],[mat(x,75,75) for x in d['D']],digest(raw)

def lattice_point(x,upper):
    m,e=x.man_exp();m=int(m);e=int(e)+768
    return m<<e if e>=0 else (-(-m//(1<<-e)) if upper else m//(1<<-e))

def binary_block(A,path):
    values=[]
    for i in range(A.nrows()):
        row=[]
        for j in range(A.ncols()):
            x=A[i,j]
            need(x.is_finite(),'finite binary entry')
            l,u=lattice_point(x.lower(),False),lattice_point(x.upper(),True)
            need(l<=u,'binary endpoints')
            row.append((l,u))
        values.append(row)
    n,m=A.nrows(),A.ncols()
    b=pack(values,n,m)
    need(unpack(b,n,m)==values,'exact binary roundtrip')
    path.write_bytes(b)
    return {'name':path.name,'sha256':digest(b),'bytes':len(b),'shape':[n,m]}

def evaluate(args):
    index=args.panel;need(index in SOURCES,'pilot index')
    gd=singleton(args.geometry,GEOZIP,36532331,'J3600.json',GEO)
    need(gd['schema']=='NUMERIA.V186S15.J3600.1' and gd['N']==3600 and gd['dimension']==3000 and gd['rank']==12 and gd['gram_sha256']==h.GRAM_SHA and gd['source_nodes_sha256']==h.NODES_SHA and gd['operator_certified'] is False and len(gd['J'])==2,'geometry context')
    pd=singleton(args.pilot,PILOTZIP,69157112,'pilot.json',PILOT)
    need(pd['schema']=='NUMERIA.V186S15.RESPONSE_PILOT.1' and pd['N']==3600 and pd['dimension']==3612 and pd['bits']==768 and pd['geometry_member_sha256']==GEO and pd['gram_sha256']==h.GRAM_SHA and pd['rule_sha256']==RULE_SHA and pd['full_quadrature'] is False,'pilot context')
    samples={q['node']:q for q in pd['rows'] if q['panel']==index}
    need(sorted(samples)==list(SPOTS),'pilot nodes')
    width,points,w,errors,inverse,geometry=h.basis_records(args.prepared)
    a=h.ball(width);pi=arb.pi()
    norm50,atoms,j50,_=h.samples(a,points,w,errors,inverse,geometry)
    norms=[(-1)**(n//2)*(2*a*(2*n+1)/pi).sqrt() for n in range(2*N)]
    source_errors=[arb(0,(h.ball(e)*(2*a/pi).sqrt()).upper()) for e in errors]
    basis=(pi,r.common_moments(points,atoms,w),source_errors,inverse,norms[:1200],norm50,j50)
    J=[]
    for p,arr in enumerate(gd['J']):
        need(len(arr)==3000 and all(len(row)==12 for row in arr),'geometry dimensions')
        q=mat(arr[:400],400,12)
        compare(block(q,0,50,0,12),j50[p],'J50 overlap')
        J.append(q)
    nodes,report=bound_nodes()
    need(report['GL144_source_binding'] is True and len(nodes)==144 and all(g>0 for _,g in nodes),'rule')
    betas=[F(b['beta_exact']) for b in h.historical_beta(replay_source=True)['bands']]
    l,u,k=r.panel_schedule()[index];mid,half=h.ball((l+u)/2),h.ball((u-l)/2)
    oldB,oldD,oldpin=old_panel(args.old,index,l,u,betas[k])
    prevB,prevD,prevpin=previous_panel(args.previous,index,l,u,betas[k],oldpin)
    lastB,lastD,lastpin=latest_panel(args.latest,index,l,u,betas[k],oldpin,prevpin)
    freq=[(arb(q).log(),2*arb(p).log()/arb(q).sqrt()) for q,p in h.PRIMES]
    rows=[[],[]];scaled=[[],[]];weights=[];prefix_checks=spot_checks=0
    for i,(x,g) in enumerate(nodes):
        t=mid+half*x;arg=a*t;wg=half*g;weights.append(wg)
        bs=bessels_at_point(arg.mid(),2*N-1);er=arb(0,(arg.rad()/2).upper())
        def evaluator(xx):
            need(xx.lower()==arg.lower() and xx.upper()==arg.upper(),'Bessel argument binding')
            return bs,er
        oldv,old,detail=r.moment_responses(a,t,basis,evaluator,details=i in SPOTS)
        symbol=acb(arb(1)/4,t/2).digamma().real-pi.log()-2-h.ball(betas[k])
        symbol-=sum((c*(f*t).cos() for f,c in freq),arb(0))
        need(wg>0 and abs(symbol)<22,'weight/symbol')
        for p in (0,1):
            moment=arb_mat(12,1,old[p][-12:]);proj=J[p]*moment
            v=[norms[n]*(bs[n]+er)-proj[j,0] for j,n in enumerate(range(1200+p,2*N,2))]
            need(all(x.overlaps(y) for x,y in zip(v[:50],oldv[p],strict=True)),'nodal V650 prefix')
            prefix_checks+=50
            row=old[p]+v;need(len(row)==1012 and all(y.is_finite() for y in row),'finite row')
            if i in SPOTS:
                ref=samples[i];need(ref['band']==k and wg.overlaps(iv(ref['weight'])) and symbol.overlaps(iv(ref['symbol'])),'pilot weight/symbol')
                need(len(ref['response'])==2 and len(ref['response'][p])==3612,'pilot response shape')
                need(all(y.overlaps(iv(z)) for y,z in zip(row,ref['response'][p][:1012],strict=True)),'S16 nodal overlap')
                spot_checks+=1012
            rows[p].extend(row);scaled[p].extend(wg*symbol*y for y in row[612:])
        if i in SPOTS:
            r.cylindrical_spot(detail)
            for bits in (1536,3072,6144,8192):
                with ctx.workprec(bits):
                    z=arg.mid();n=1999
                    y=(arb.pi()/(2*z)).sqrt()*z.bessel_j(arb(n)+arb(1)/2)
                    good=y.is_finite() and y.rad()<arb((1,-720))
                    if good:need((y+er).overlaps(bs[n]+er),'new degree cylinder')
                if good:break
            need(good,'cylindrical precision exhausted')
        if (i+1)%24==0:print('panel',index,'nodes',i+1,flush=True)
    need(sum(weights,arb(0)).contains(h.ball(u-l)),'panel mass')
    B=[];D=[];old_count=block_count=prev_count=last_count=0
    for p in (0,1):
        # whole products and independent 24-node blocks enclose the same sum.
        X=arb_mat(144,1012,rows[p]);Y=arb_mat(144,400,scaled[p])
        T=X.transpose()*Y;T2=arb_mat(1012,400)
        for i in range(0,144,24):
            T2+=block(X,i,i+24,0,1012).transpose()*block(Y,i,i+24,0,400)
        block_count+=compare(T,T2,'blocked product')
        old_count+=compare(block(T,0,612,0,50),oldB[p],'archived B prefix')
        old_count+=compare(block(T,612,662,0,50),oldD[p],'archived D prefix')
        # Keep only new mixed and diagonal blocks. Cross metric is a separate term.
        prev_count+=compare(block(T,0,662,50,75),prevB[p],'archived N675 B increment')
        prev_count+=compare(block(T,662,687,50,75),prevD[p],'archived N675 D increment')
        last_count+=compare(block(T,0,687,75,150),lastB[p],'archived N750 B increment')
        last_count+=compare(block(T,687,762,75,150),lastD[p],'archived N750 D increment')
        cross=block(T,0,762,150,400);diag=sym(block(T,762,1012,150,400))
        need(all(x.is_finite() for x in cross.entries()+diag.entries()),'finite blocks')
        B.append(binary_block(cross,args.out/f'panel-{index:03d}-1000-p{p}-B.bin.gz'))
        D.append(binary_block(diag,args.out/f'panel-{index:03d}-1000-p{p}-D.bin.gz'))
    need(old_count==66200 and prev_count==34350 and last_count==114300 and block_count==809600 and prefix_checks==14400 and spot_checks==8096,'control counts')
    record={'schema':'NUMERIA.V186S25.RAW_PANEL1000.1','N':N,'old_dimension':OLD,'new_dimension':NEW,'bits':768,'panel':index,'interval':[str(l),str(u)],'band':k,'beta_exact':str(betas[k]),'nodes':list(range(144)),'geometry_member_sha256':GEO,'pilot_member_sha256':PILOT,'gram_sha256':h.GRAM_SHA,'source_nodes_sha256':h.NODES_SHA,'rule':report,'old_artifact_id':SOURCES[index][0],'old_transport_sha256':SOURCES[index][1],'old_member_sha256':oldpin,'previous_artifact_id':PREV[index][0],'previous_transport_sha256':PREV[index][1],'previous_member_sha256':prevpin,'previous_prefix_intersections':prev_count,'latest_artifact_id':LATEST[index][0],'latest_transport_sha256':LATEST[index][1],'latest_member_sha256':lastpin,'latest_prefix_intersections':last_count,'encoding':'NMRD1 fixed 768-bit lattice','old_prefix_intersections':old_count,'blocked_product_intersections':block_count,'nodal_prefix_intersections':prefix_checks,'pilot_response_intersections':spot_checks,'cylindrical_spot_nodes':4,'B':B,'D':D,'factor_sha256':None,'full_panel':True,'full_quadrature':False,'operator_certified':False,'RH_certified':False}
    raw=gzip.compress(json.dumps(record,sort_keys=True,separators=(',',':')).encode(),compresslevel=1,mtime=0)
    stem=f'panel-{index:03d}-1000'
    (args.out/(stem+'.json.gz')).write_bytes(raw)
    (args.out/(stem+'.sha256')).write_text(digest(raw)+'\n')
    print('completed panel',index,'old prefix',old_count,'blocked',block_count,'pilot spots',spot_checks,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--prepared',type=Path,required=True)
    p.add_argument('--geometry',type=Path,required=True)
    p.add_argument('--pilot',type=Path,required=True)
    p.add_argument('--old',type=Path,required=True)
    p.add_argument('--previous',type=Path,required=True)
    p.add_argument('--latest',type=Path,required=True)
    p.add_argument('--panel',type=int,required=True)
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    with ctx.workprec(768):evaluate(args)
