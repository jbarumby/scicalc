"""V97 incremental pilot 600 with the same exact Q600 moment coordinates."""
import argparse,gzip,hashlib,json,tempfile
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from zipfile import ZipFile
from flint import arb,arb_mat,ctx
from NUMERIA_P93V40.edge_sinc import endpoint_coefficients
from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V85.prime23 import ball,check,prime_terms,scalar_budget,A_HI,OMEGA
from NUMERIA_P93V88.gram import identity,matrix_bounds
from NUMERIA_P93V89 import ordinary as O
from NUMERIA_P93V89.provenance import read_gram
from NUMERIA_P93V91 import joint as J
from NUMERIA_P93V91.upgrade import overlap_check
from NUMERIA_P93V93A.stable import maxrad
from NUMERIA_P93V93B.joint import authenticate as authenticate_v93a,stable_joint,budget,gate,sym,unpack
from NUMERIA_P93V94A.operator_budget import operator_error,PI_LO
from NUMERIA_P93V95A import pilot as P
from NUMERIA_P93V96 import pilot as V96
from NUMERIA_P93V95A.nodes import configure,fresh_gram,source,NODES,BITS
from NUMERIA_P93V92.exact_decimal import fraction_to_text as txt,fraction_from_text

M=600
OLD=400
RANK=12
NEW=M-OLD
SHARDS=24
ORDER=24
PREFIXES=(400,450,500,550,600)
SHA96='782cf7e3464ef970e40ce92265bb04b38350e7537d105667c65274818bad7f4c'
SHA_PREP='4c4a7499c08f0549f950320a6e2c0e78466bb0a46d085b1985431b8951065126'

def sha(path):return P.sha(path)
def write(path,obj):P.write(path,obj)
def pack(path,obj):P.pack(path,obj)
def load(path):return P.load(path)

def previous(archive,prepared):
    data,mf=P.exact_zip(archive,SHA96)
    check(set(data)=={'SHA256SUMS','joint.json.gz','ordinary.json.gz','replay.log'},'V96 exact membership')
    h=json.loads(gzip.decompress(data['joint.json.gz']))
    o=json.loads(gzip.decompress(data['ordinary.json.gz']))
    check(h['schema']=='NUMERIA.P93V96.PILOT400.1' and h['pilot400_certified'] is True and h['pilot200_certified'] is True
          and h['modes']==OLD and h['rank']==RANK and h['bits']==BITS
          and h['ordinary_sha256']==mf['ordinary.json.gz']
          and h['prepared_sha256']==o['prepared_sha256'],'V96 head and ordinary binding')
    check(sha(prepared)==SHA_PREP,'V96 prepared ZIP pinned')
    with ZipFile(prepared) as z:
        names=z.namelist()
        check(len(set(names))==len(names) and set(names)=={'prepared.json.gz','release.json','refined-gram.json','nodes.json','replay.log'},'prepared membership')
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp)
            for name in names:(d/name).write_bytes(z.read(name))
            oldprep,g,psha=V96.preflight(d)
            nodes=P.read(d/'nodes.json')
    check(h['prepared_sha256']==psha and oldprep['ordinary_mass_exact']==o['mass_exact'],'prepared and assembly binding')
    check([p['parity'] for p in h['parities']]==[0,1] and all([r['legendre_modes'] for r in p['prefixes']]==[200,250,300,350,400] and all(r['certified'] is True and r['joint_congruence']['status']=='certified' and r['residual_schur']['status']=='certified' for r in p['prefixes']) for p in h['parities']),'both methods and every V96 prefix')
    return h,o,g,nodes,oldprep,mf

def take(A,n,m):
    ids=list(range(n))+list(range(m,m+RANK))
    return arb_mat(len(ids),len(ids),[A[i,j] for i in ids for j in ids])

def slim(r):
    # Keep the exact gates and floors, discard redundant large Schur
    # matrix payloads; full head intervals are exported separately.
    r=dict(r)
    direct=r.get('interval_schur')
    if isinstance(direct,dict):
        r['interval_schur']={k:v for k,v in direct.items() if k not in ('schur_intervals','schur_debit_intervals')}
    return r

def prepare(args):
    check(M==600 and OLD<M and RANK==12,'last fixed Q600 pilot; do not extend M beyond 600')
    out=args.out;out.mkdir(parents=True,exist_ok=True)
    with ctx.workprec(BITS):
        prior=authenticate_v93a(args.v93a)
        h,o,prev,oldnodes,oldprep,mf=previous(args.v96,args.oldprep)
        for p in h['parities']:
            r=gate(unpack(p['head_lower_intervals']),OLD,OLD)
            check(r['certified'],'archived V96 400+12 replay')
            print('V96 400+12 recertified',p['parity'],flush=True)
    configure();report=fresh_gram(out);overlap_check(report,read_gram());overlap_check(report,prev)
    check(P.read(out/'nodes.json')==oldnodes,'same rational nodes and source context')
    width,src=source()
    check(F(oldprep['width_exact'])==width and report['source_interpolation_errors_exact']==prev['source_interpolation_errors_exact'],'same width and Hilbert errors')
    with ctx.workprec(BITS):
        a=ball(width);_,gamma,epsilon=scalar_budget(width,prime_terms());bgt=budget(width,gamma,epsilon)
        exc,xerr,xlog=stable_joint(width,src,report,M,prior)
        regs,rs,kerr,rerr,extra_edges,grams=P.low_and_bands(a,width,src,report,M,bgt)
        mass=F(oldprep['ordinary_mass_exact']);oerr=operator_error(A_HI,PI_LO,mass,ORDER)
        check(oerr==F(oldprep['ordinary_operator_error_exact']) and kerr==F(oldprep['regular_operator_error_exact'])
              and rerr==F(oldprep['directional_operator_error_exact']),'unchanged analytical GL budget')
        edges=endpoint_coefficients(M,width=width,omega=OMEGA)
        z=a/2;scale=(arb.pi()/(2*z)).sqrt()
        poles=[scale*(2*a*(2*n+1)).sqrt()*z.bessel_i(arb(2*n+1)/2) for n in range(2*M)]
        check(a.exp()<5,'pole norm')
        tail=ball(F(16,factorial(1200)**2));pole_error=(4*(5*tail).sqrt()+2*tail).upper()
        parities=[]
        for p in (0,1):
            edge=arb_mat(M+RANK,1,list(edges[p])+extra_edges[p]);pole=arb_mat(M+RANK,1,poles[p::2]+[arb(0)]*RANK)
            loss=(ball(kerr)+ball(rerr)+xerr[p]+epsilon+ball(bgt['pole'])+pole_error).upper()
            H=sym(2*identity(M+RANK)+regs[p]-exc[p]-rs[p]+2*(-1)**p*pole*pole.transpose()
                    -(gamma+ball(bgt['edge']))*edge*edge.transpose()-loss*identity(M+RANK))
            small=sym(take(H,OLD,M)-unpack(o['parities'][p])-ball(oerr)*identity(OLD+RANK))
            replay=slim(gate(small,OLD,OLD))
            print(json.dumps({'parity':p,'replay400':replay['certified'],'regular_radius':float(maxrad(regs[p])),
                    'exceptional_error':float(xerr[p]),'loss_before_ordinary':float(loss)}),flush=True)
            parities.append({'parity':p,'head_before_ordinary':matrix_bounds(H),'replay400':replay,
                  'regular_radius_upper_dyadic':dyadic(maxrad(regs[p])),'exceptional_error_upper_dyadic':dyadic(xerr[p]),
                  'loss_before_ordinary_upper_dyadic':dyadic(loss),'directional_radius_upper_dyadic':dyadic(maxrad(rs[p]))})
        passed=all(p['replay400']['certified'] for p in parities)
        rec={'schema':'NUMERIA.P93V97.PREPARED.1','modes':M,'old_modes':OLD,'rank':RANK,'bits':BITS,'nodes':NODES,
             'width_exact':txt(width),'ordinary_order':ORDER,'regular_order':144,'ordinary_mass_exact':txt(mass),
             'ordinary_operator_error_exact':txt(oerr),'regular_operator_error_exact':txt(kerr),'directional_operator_error_exact':txt(rerr),
             'gram_sha256':sha(out/'refined-gram.json'),'nodes_sha256':sha(out/'nodes.json'),'source_v96_manifest':mf,
             'source_v96_zip_sha256':SHA96,'source_v96_prepared_sha256':SHA_PREP,'parities':parities,'release_ordinary_shards':passed}
        pack(out/'prepared.json.gz',rec)
        write(out/'release.json',{'release':passed,'prepared_sha256':sha(out/'prepared.json.gz'),
             'gram_sha256':rec['gram_sha256'],'nodes_sha256':rec['nodes_sha256']})
        check(passed,'new 400+12 replay must pass before new ordinary blocks')

def preflight(d):
    d=Path(d);r=P.read(d/'release.json');h=load(d/'prepared.json.gz')
    check(r['release'] is True and h['release_ordinary_shards'] is True and r['prepared_sha256']==sha(d/'prepared.json.gz')
          and h['gram_sha256']==r['gram_sha256']==sha(d/'refined-gram.json')
          and h['nodes_sha256']==r['nodes_sha256']==sha(d/'nodes.json')
          and h['schema']=='NUMERIA.P93V97.PREPARED.1' and h['modes']==M and h['old_modes']==OLD
          and h['bits']==BITS and h['nodes']==NODES and h['ordinary_order']==ORDER
          and h['source_v96_zip_sha256']==SHA96 and h['source_v96_prepared_sha256']==SHA_PREP
          and all(p['replay400']['certified'] for p in h['parities']),'authenticated release')
    return h,P.read(d/'refined-gram.json'),r['prepared_sha256']

class Incremental:
    def __init__(self,old,new):
        self.old=old;self.new=new
        self.cross=[arb_mat(old,new),arb_mat(old,new)];self.diagonal=[arb_mat(new,new),arb_mat(new,new)]
        self.a=[[],[]];self.b=[[],[]];self.w=[[],[]]
    def add(self,p,old,new,scale):
        check(len(old)==self.old and len(new)==self.new,'sample geometry')
        self.a[p].extend(old);self.b[p].extend(new);self.w[p].extend(scale*x for x in new)
    def flush(self):
        for p in (0,1):
            n=len(self.a[p])//self.old
            if n:
                A=arb_mat(n,self.old,self.a[p]);B=arb_mat(n,self.new,self.b[p]);W=arb_mat(n,self.new,self.w[p])
                self.cross[p]+=A.transpose()*W
                self.diagonal[p]+=B.transpose()*W
                self.a[p].clear();self.b[p].clear();self.w[p].clear()
    def finish(self):
        self.flush()
        return self.cross,[sym(x) for x in self.diagonal]

def segment(cells,index):
    check(0<=index<SHARDS,'valid shard index')
    return len(cells)*index//SHARDS,len(cells)*(index+1)//SHARDS

def ordinary(args):
    out=args.out;out.mkdir(parents=True,exist_ok=True)
    h,report,psha=preflight(args.prepared)
    configure();width,src=source()
    check(F(h['width_exact'])==width and [fraction_from_text(x) for x in report['source_interpolation_errors_exact']]==[e for s in src for e in s['errors']],'same Gram source')
    cells=O._ordinary_cells();l,r=segment(cells,args.index)
    with ctx.workprec(BITS):
        a=ball(width);check(1/(1-1200*1201/(a*4500)**2).sqrt()<ball(O.RICCATI_CAP),'Riccati range')
        prep=O._moment_data(a,src,report)
        nodes=[arb.legendre_p_root(ORDER,j,weight=True) for j in range(ORDER)]
        check(all(w>0 for _,w in nodes),'positive GL weights')
        acc=Incremental(OLD+RANK,NEW)
        for index,(left,density) in enumerate(cells[l:r]):
            mid=(arb(left)+arb(1)/2)/16;mass=ball(F(density,16000000))
            for x,w in nodes:
                t=mid+x/32;b,c=O._riccati_pair(a*t);response=O._responses(t,b,c,prep)
                legs=J.bessel_row(a,t,M)
                for p in (0,1):acc.add(p,legs[p][:OLD]+response[p],legs[p][OLD:],mass*w/2)
            if index%8==7:acc.flush()
            if index%256==255:print('shard',args.index,'integrated',index+1,'of',r-l,flush=True)
        C,D=acc.finish()
        rec={'schema':'NUMERIA.P93V97.INCREMENTAL_SHARD.1','prepared_sha256':psha,'index':args.index,
             'start':l,'stop':r,'cells_sha256':P.digest_cells(cells[l:r]),
             'mass_exact':txt(F(sum(v for _,v in cells[l:r]),16000000)),'old_modes':OLD,'modes':M,
             'order':ORDER,'bits':BITS,'parities':[{'cross':matrix_bounds(C[p]),'new':matrix_bounds(D[p])} for p in (0,1)]}
        path=out/f'shard-{args.index}.json.gz';pack(path,rec)
        (out/'SHA256SUMS').write_text(f'{sha(path)}  {path.name}\n')

def join(A,C,D,old=OLD,rank=RANK):
    # A is ordered old Legendre, moments; D contains new Legendre.
    n=D.nrows();k=old+rank;check(A.nrows()==A.ncols()==k and C.nrows()==k and C.ncols()==n and D.ncols()==n,'incremental join shape')
    B=arb_mat(k+n,k+n,[A[i,j] if i<k and j<k else C[i,j-k] if i<k
                   else C[j,i-k] if j<k else D[i-k,j-k] for i in range(k+n) for j in range(k+n)])
    ids=list(range(old))+list(range(k,k+n))+list(range(old,k))
    return sym(arb_mat(k+n,k+n,[B[i,j] for i in ids for j in ids]))

def assemble(args):
    out=args.out;out.mkdir(parents=True,exist_ok=True)
    h,report,psha=preflight(args.prepared)
    data,mf=P.exact_zip(args.v96,SHA96)
    check(mf==h['source_v96_manifest'],'same archive as preparation')
    old=json.loads(gzip.decompress(data['ordinary.json.gz']))
    check(old['mass_exact']==h['ordinary_mass_exact'],'old mass identity')
    cells=O._ordinary_cells();mass=F(0)
    with ctx.workprec(BITS):
        C=[arb_mat(OLD+RANK,NEW),arb_mat(OLD+RANK,NEW)];D=[arb_mat(NEW,NEW),arb_mat(NEW,NEW)]
        shard_hashes=[]
        for i in range(SHARDS):
            d=args.shards/f'ordinary-{i}';path=d/f'shard-{i}.json.gz'
            digest=sha(path);check((d/'SHA256SUMS').read_text().split()==[digest,path.name],'shard manifest');shard_hashes.append(digest)
            s=load(path);l,r=segment(cells,i)
            check(s['schema']=='NUMERIA.P93V97.INCREMENTAL_SHARD.1' and s['prepared_sha256']==psha
                and s['index']==i and s['start']==l and s['stop']==r and s['cells_sha256']==P.digest_cells(cells[l:r])
                and s['old_modes']==OLD and s['modes']==M and s['order']==ORDER and s['bits']==BITS
                and F(s['mass_exact'])==F(sum(v for _,v in cells[l:r]),16000000),'shard exact partition')
            mass+=F(s['mass_exact'])
            for p in (0,1):
                x,y=unpack(s['parities'][p]['cross']),unpack(s['parities'][p]['new'])
                check(x.nrows()==OLD+RANK and x.ncols()==NEW and y.nrows()==y.ncols()==NEW,'new blocks shape')
                C[p]+=x;D[p]+=y
        check(mass==F(h['ordinary_mass_exact']) and len(cells)==36990,'all cells exactly once')
        err=F(h['ordinary_operator_error_exact']);result=[];ordinary=[]
        for p in (0,1):
            old_block=unpack(old['parities'][p]);Omat=join(old_block,C[p],sym(D[p]))
            check(all(x.overlaps(y) for x,y in zip(take(Omat,OLD,M).entries(),old_block.entries(),strict=True)),'reused block binding')
            H=sym(unpack(h['parities'][p]['head_before_ordinary'])-Omat-ball(err)*identity(M+RANK))
            rows=[]
            for n in PREFIXES:
                r=slim(gate(take(H,n,M),n,n));rows.append(r)
                print(json.dumps({'parity':p,'modes':n,'certified':r['certified'],'joint':r['joint_congruence']['status'],'schur':r['residual_schur']['status']}),flush=True)
                if not r['certified']:break
            result.append({'parity':p,'head_lower_intervals':matrix_bounds(H),'head_radius_upper_dyadic':dyadic(maxrad(H)),
                           'ordinary_radius_upper_dyadic':dyadic(maxrad(Omat)),'prefixes':rows})
            ordinary.append(matrix_bounds(Omat))
        passed=all(len(p['prefixes'])==len(PREFIXES) and all(r['certified'] and r['joint_congruence']['status']=='certified' and r['residual_schur']['status']=='certified' for r in p['prefixes']) for p in result)
        pack(out/'ordinary.json.gz',{'prepared_sha256':psha,'mass_exact':txt(mass),'parities':ordinary,
             'reused_v96_ordinary_sha256':mf['ordinary.json.gz'],'shard_sha256':shard_hashes})
        pack(out/'joint.json.gz',{'schema':'NUMERIA.P93V97.PILOT600.1','prepared_sha256':psha,
             'ordinary_sha256':sha(out/'ordinary.json.gz'),'modes':M,'rank':RANK,'bits':BITS,'parities':result,
             'pilot200_certified':True,'pilot400_certified':True,'pilot600_certified':passed,'crossing_certified':False,'global_riemann_hypothesis_certified':False})
        print('pilot600_certified',passed,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest='command',required=True)
    x=sub.add_parser('prepare')
    for k in ('v93a','v96','oldprep','out'):x.add_argument('--'+k,type=Path,required=True)
    x=sub.add_parser('ordinary')
    for k in ('prepared','out'):x.add_argument('--'+k,type=Path,required=True)
    x.add_argument('--index',type=int,required=True)
    x=sub.add_parser('assemble')
    for k in ('prepared','shards','v96','out'):x.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();{'prepare':prepare,'ordinary':ordinary,'assemble':assemble}[a.command](a)
