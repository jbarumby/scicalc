"""V95A: gated 200+12 pilot with authenticated, disjoint ordinary shards."""
import argparse,gzip,hashlib,json
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from zipfile import ZipFile
from flint import acb,arb,arb_mat,ctx
from NUMERIA_P93V40.bessel_energy import bessels_at_point
from NUMERIA_P93V40.edge_sinc import endpoint_coefficients
from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V85.prime23 import (ball,check,prime_terms,scalar_budget,quadrature,OMEGA,A_HI)
from NUMERIA_P93V88.gram import identity,matrix_bounds
from NUMERIA_P93V89 import ordinary as O,low_couplings as K
from NUMERIA_P93V89.provenance import read_gram
from NUMERIA_P93V89.basis import decode
from NUMERIA_P93V91 import joint as J
from NUMERIA_P93V91.upgrade import overlap_check
from NUMERIA_P93V93A.stable import maxrad
from NUMERIA_P93V93B.joint import authenticate as authenticate_v93a,stable_joint,budget,split_panels,gate,sym,unpack
from NUMERIA_P93V94A.operator_budget import operator_error,PI_LO
from NUMERIA_P93V92.exact_decimal import fraction_to_text as txt,fraction_from_text
from .nodes import configure,fresh_gram,source,NODES,BITS

M=200
RANK=12
SHARDS=8
ORDER=24
PREFIXES=(64,80,100,128,160,200)
SHA94='2a24212b6816846bacc709fd28a1ea1703f5cd07f8918ee5a029d4f6ae2fcc8d'
SHAA='350a78fde6db2d4930cf95cd49f45812fd4bfdaf40a4c7b975bfeb50dd162ac0'
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def read(path):return json.loads(Path(path).read_text())
def write(path,obj):Path(path).write_text(json.dumps(obj,separators=(',',':'))+'\n')
def pack(path,obj):
    Path(path).write_bytes(gzip.compress(json.dumps(obj,separators=(',',':')).encode(),mtime=0))
def load(path):return json.loads(gzip.decompress(Path(path).read_bytes()))
def exact_zip(path,expected):
    check(sha(path)==expected,'pinned ZIP transport hash')
    with ZipFile(path) as z:
        names=z.namelist()
        check(len(set(names))==len(names) and 'SHA256SUMS' in names,'unique ZIP membership')
        data={n:z.read(n) for n in names}
    manifest={}
    for line in data['SHA256SUMS'].decode('ascii').splitlines():
        h,n=line.split();n=n.removeprefix('./')
        check(n not in manifest,'unique manifest member');manifest[n]=h
    check(manifest=={n:hashlib.sha256(v).hexdigest() for n,v in data.items() if n!='SHA256SUMS'},'full ZIP manifest')
    return data,manifest

def tight_boundary(a,t):
    x=a*t
    if x<300:
        # Same proven Rodrigues bound, but only where it is negligible.
        n=K.LAST
        disk=(x**n*ball(F(2**n*factorial(n),factorial(2*n+1)))).upper()
        return arb(0,disk),arb(0,(disk*x/(2*n+3)).upper())
    js=bessels_at_point(x.mid(),K.LAST+1)
    err=arb(0,(x.rad()/2).upper())
    return js[K.LAST]+err,js[K.LAST+1]+err

def low_and_bands(a,width,src,report,m,b):
    terms=prime_terms();q=quadrature(terms)
    entry=F(q['entry_error_upper_exact'])/4**48
    # Unweighted transform product bound on E4: sqrt(2a/pi)^2 exp(2a|Im z|).
    # Near panel height<=15/64, far<=15. Existing V85 envelopes dominate.
    for height,cap in [(F(15,64),100),(15,10**41)]:
        check(2*a/arb.pi()*(2*a*ball(height)).exp()<cap,'unweighted band envelope')
    groups,edges=K.prepare_groups(a,src,width)
    inverse=K.inverse_bases(report)
    nodes=[arb.legendre_p_root(144,j,weight=True) for j in range(144)]
    check(all(w>0 for _,w in nodes),'positive GL144')
    reg=J.Accumulator(m+RANK)
    grams=[J.Accumulator(m+RANK) for _ in b['betas']]
    for l,r,i in split_panels():
        half=ball((r-l)/2);mid=ball((l+r)/2)
        for x,w in nodes:
            t=mid+half*x
            symbol=acb(arb(1)/4,t/2).digamma().real-arb.pi().log()-2
            symbol-=sum((amp*(f*t).cos() for f,amp in terms),arb(0))
            response=K.evaluate(a,t,tight_boundary(a,t),groups)
            legs=J.bessel_row(a,t,m)
            for p in (0,1):
                v=legs[p]+list((inverse[p]*arb_mat(RANK,1,response[p])).entries())
                reg.add(p,v,half*w*symbol);grams[i].add(p,v,half*w)
        reg.flush();grams[i].flush()
    g=[x.finish() for x in grams]
    # Subdivision preserves total panel length and reduces ellipse height.
    # A weighted sum has entry error <= max(beta) times the full unweighted
    # error, since each subpanel pays its own length exactly once.
    direction=[sym(sum((ball(c)*v[p] for c,v in zip(b['betas'],g,strict=True)),
                        arb_mat(m+RANK,m+RANK))) for p in (0,1)]
    return reg.finish(),direction,entry,entry*max(b['betas']),[list((inverse[p]*arb_mat(RANK,1,edges[p])).entries()) for p in (0,1)],g


def authenticate(v94,v94a):
    data,mf=exact_zip(v94,SHA94);dataa,mfa=exact_zip(v94a,SHAA)
    h=json.loads(data['joint-schur.json']);g=json.loads(data['refined-gram.json']);o=json.loads(data['ordinary-signed.json']);b=json.loads(dataa['operator-budget.json'])
    check(h['schema']=='NUMERIA.P93V94.DIRECTIONAL_JOINT.1' and h['all_small_prefixes_certified'] is True
          and h['modes']==64 and h['moment_rank']==12 and h['ordinary_sha256']==mf['ordinary-signed.json']
          and h['components_sha256']==mf['components.json'] and h['v93b_handoff_sha256']==mf['handoff.json'],'V94 context')
    check(b['schema']=='NUMERIA.P93V94A.DIMENSION_FREE_QUADRATURE.1'
          and b['dimension_factor_removed_for_analytic_GL_only'] is True
          and F(b['width_exact'])==F(g['width_exact'])==F(h['width_exact'])
          and o['all_cells']==36990 and o['modes']==64,'V94A context')
    for p in h['parities']:
        H=unpack(p['head_lower_intervals']);r=gate(H,64,64)
        check(r['certified'],'replay V94 64+12')
        print('V94 64+12 recertified',p['parity'],flush=True)
    return h,g,o,b,mf,mfa

def take(A,n,m):
    ids=list(range(n))+list(range(m,m+RANK))
    return arb_mat(len(ids),len(ids),[A[i,j] for i in ids for j in ids])

def prepare(args):
    out=args.out;out.mkdir(parents=True,exist_ok=True)
    with ctx.workprec(BITS):
        prior=authenticate_v93a(args.v93a)
        h,prev,o,b,mf,mfa=authenticate(args.v94,args.v94a)
    configure();report=fresh_gram(out);overlap_check(report,read_gram());overlap_check(report,prev)
    width,src=source()
    check(F(h['width_exact'])==width,'same width')
    with ctx.workprec(BITS):
        a=ball(width);_,gamma,epsilon=scalar_budget(width,prime_terms());bgt=budget(width,gamma,epsilon)
        exc,xerr,xlog=stable_joint(width,src,report,M,prior)
        regs,rs,kerr,rerr,extra_edges,grams=low_and_bands(a,width,src,report,M,bgt)
        mass=F(b['weighted_mass_exact'])
        oerr=operator_error(A_HI,PI_LO,mass,ORDER)
        check(oerr==F(next(r for r in b['ordinary_orders'] if r['order']==ORDER)['new_operator_upper_exact']),'V94A exact ordinary bound')
        check(kerr==F(b['regular_GL120_operator_error_upper_exact'])/4**48,'dimension-free GL144')
        edges=endpoint_coefficients(M,width=width,omega=OMEGA)
        z=a/2;scale=(arb.pi()/(2*z)).sqrt()
        poles=[scale*(2*a*(2*n+1)).sqrt()*z.bessel_i(arb(2*n+1)/2) for n in range(2*M)]
        check(a.exp()<5,'pole norm')
        tail=ball(F(16,factorial(1200)**2));pole_error=(4*(5*tail).sqrt()+2*tail).upper()
        parities=[]
        for p in (0,1):
            edge=arb_mat(M+RANK,1,list(edges[p])+extra_edges[p])
            pole=arb_mat(M+RANK,1,poles[p::2]+[arb(0)]*RANK)
            # No dimension multiplier on V94A analytic GL errors.
            # Ordinary GL error not charged here; charged once at assembly.
            loss=(ball(kerr)+ball(rerr)+xerr[p]+epsilon+ball(bgt['pole'])+pole_error).upper()
            H=sym(2*identity(M+RANK)+regs[p]-exc[p]-rs[p]+2*(-1)**p*pole*pole.transpose()
                    -(gamma+ball(bgt['edge']))*edge*edge.transpose()-loss*identity(M+RANK))
            # Prior ordinary GL24 numerical sums are valid enclosures of the
            # same exact GL operator, for the compressed 64+12 coordinates.
            small=sym(take(H,64,M)-unpack(o['parities'][p])-ball(oerr)*identity(64+RANK))
            replay=gate(small,64,64)
            print(json.dumps({'parity':p,'replay64':replay['certified'],'regular_radius':float(maxrad(regs[p])),
                 'exceptional_error':float(xerr[p]),'loss_before_ordinary':float(loss)}),flush=True)
            parities.append({'parity':p,'head_before_ordinary':matrix_bounds(H),'replay64':replay,
                'regular_radius_upper_dyadic':dyadic(maxrad(regs[p])),
                'exceptional_error_upper_dyadic':dyadic(xerr[p]),'loss_before_ordinary_upper_dyadic':dyadic(loss),
                'directional_radius_upper_dyadic':dyadic(maxrad(rs[p])),
                'band_radius_upper_dyadic':[dyadic(maxrad(g[p])) for g in grams]})
        passed=all(p['replay64']['certified'] for p in parities)
        record={'schema':'NUMERIA.P93V95A.PREPARED.1','modes':M,'rank':RANK,'bits':BITS,'nodes':NODES,'width_exact':txt(width),
             'ordinary_order':ORDER,'regular_order':144,'ordinary_mass_exact':txt(mass),'ordinary_operator_error_exact':txt(oerr),
             'regular_operator_error_exact':txt(kerr),'directional_operator_error_exact':txt(rerr),
             'gram_sha256':sha(out/'refined-gram.json'),'nodes_sha256':sha(out/'nodes.json'),
             'source_v94_manifest':mf,'source_v94a_manifest':mfa,'parities':parities,'release_ordinary_shards':passed,
             'pilot200_certified':False,'pilot400_certified':False,'crossing_certified':False}
        pack(out/'prepared.json.gz',record)
        write(out/'release.json',{'release':passed,'prepared_sha256':sha(out/'prepared.json.gz'),
            'gram_sha256':record['gram_sha256'],'nodes_sha256':record['nodes_sha256']})
        check(passed,'new 64+12 replay must pass before any ordinary shard')

def preflight(directory):
    d=Path(directory);r=read(d/'release.json');h=load(d/'prepared.json.gz')
    check(r['release'] is True and h['release_ordinary_shards'] is True and r['prepared_sha256']==sha(d/'prepared.json.gz')
          and h['gram_sha256']==r['gram_sha256']==sha(d/'refined-gram.json')
          and h['nodes_sha256']==r['nodes_sha256']==sha(d/'nodes.json')
          and h['schema']=='NUMERIA.P93V95A.PREPARED.1' and h['modes']==M and h['bits']==BITS and h['nodes']==NODES
          and h['ordinary_order']==ORDER and all(p['replay64']['certified'] for p in h['parities']),'authenticated preflight')
    return h,read(d/'refined-gram.json'),r['prepared_sha256']

def segment(cells,index):
    check(0<=index<SHARDS,'valid shard')
    return len(cells)*index//SHARDS,len(cells)*(index+1)//SHARDS
def digest_cells(cells):
    return hashlib.sha256(json.dumps(cells,separators=(',',':')).encode()).hexdigest()

def ordinary(args):
    out=args.out;out.mkdir(parents=True,exist_ok=True)
    h,report,prepared_sha=preflight(args.prepared)
    configure();width,src=source()
    check(F(h['width_exact'])==width and report['nodes_per_block']==NODES and report['bits']==BITS
          and [fraction_from_text(x) for x in report['source_interpolation_errors_exact']]==[e for s in src for e in s['errors']],'same exact Gram source')
    cells=O._ordinary_cells();l,r=segment(cells,args.index)
    with ctx.workprec(BITS):
        a=ball(width)
        check(1/(1-1200*1201/(a*4500)**2).sqrt()<ball(O.RICCATI_CAP),'Riccati range')
        prep=O._moment_data(a,src,report)
        nodes=[arb.legendre_p_root(ORDER,j,weight=True) for j in range(ORDER)]
        check(all(w>0 for _,w in nodes),'positive GL weights')
        acc=J.Accumulator(M+RANK)
        for index,(left,density) in enumerate(cells[l:r]):
            mid=(arb(left)+arb(1)/2)/16;mass=ball(F(density,16000000))
            for x,w in nodes:
                t=mid+x/32
                b,c=O._riccati_pair(a*t);response=O._responses(t,b,c,prep)
                legs=J.bessel_row(a,t,M)
                for p in (0,1):acc.add(p,legs[p]+response[p],mass*w/2)
            if index%16==15:acc.flush()
            if index%512==511:print('shard',args.index,'integrated',index+1,'of',r-l,flush=True)
        matrices=acc.finish()
        result={'schema':'NUMERIA.P93V95A.ORDINARY_SHARD.1','prepared_sha256':prepared_sha,'index':args.index,
          'start':l,'stop':r,'cells_sha256':digest_cells(cells[l:r]),'mass_exact':txt(F(sum(v for _,v in cells[l:r]),16000000)),
          'modes':M,'order':ORDER,'bits':BITS,'parities':[matrix_bounds(x) for x in matrices]}
        path=out/f'shard-{args.index}.json.gz';pack(path,result)
        (out/'SHA256SUMS').write_text(f'{sha(path)}  {path.name}\n')

def assemble(args):
    out=args.out;out.mkdir(parents=True,exist_ok=True)
    h,report,prepared_sha=preflight(args.prepared)
    data,_=exact_zip(args.v94,SHA94);previous=json.loads(data['ordinary-signed.json'])
    cells=O._ordinary_cells();mass=F(0)
    with ctx.workprec(BITS):
        matrices=[arb_mat(M+RANK,M+RANK),arb_mat(M+RANK,M+RANK)]
        for i in range(SHARDS):
            d=args.shards/f'ordinary-{i}';path=d/f'shard-{i}.json.gz'
            check((d/'SHA256SUMS').read_text().split()==[sha(path),path.name],'shard manifest')
            s=load(path);l,r=segment(cells,i)
            check(s['schema']=='NUMERIA.P93V95A.ORDINARY_SHARD.1' and s['prepared_sha256']==prepared_sha
              and s['index']==i and s['start']==l and s['stop']==r and s['cells_sha256']==digest_cells(cells[l:r])
              and s['modes']==M and s['order']==ORDER and s['bits']==BITS
              and F(s['mass_exact'])==F(sum(v for _,v in cells[l:r]),16000000),'exact nonoverlapping shard identity')
            mass+=F(s['mass_exact'])
            for p in (0,1):
                A=unpack(s['parities'][p]);check(A.nrows()==A.ncols()==M+RANK,'shard dimensions')
                matrices[p]+=A
        check(mass==F(h['ordinary_mass_exact']) and len(cells)==36990,'complete ordinary coverage')
        oerr=F(h['ordinary_operator_error_exact'])
        result=[]
        for p in (0,1):
            Omat=sym(matrices[p]);old=unpack(previous['parities'][p]);new=take(Omat,64,M)
            # Same exact GL24 rule, not only same integral.
            check(all(x.overlaps(y) for x,y in zip(old.entries(),new.entries(),strict=True)),'ordinary overlap with V94')
            H=sym(unpack(h['parities'][p]['head_before_ordinary'])-Omat-ball(oerr)*identity(M+RANK))
            rows=[]
            for n in PREFIXES:
                small=take(H,n,M);r=gate(small,n,n);rows.append(r)
                print(json.dumps({'parity':p,'modes':n,'certified':r['certified'],'joint':r['joint_congruence']['status'],'schur':r['residual_schur']['status']}),flush=True)
                if not r['certified']:break
            result.append({'parity':p,'ordinary_radius_upper_dyadic':dyadic(maxrad(Omat)),
              'head_radius_upper_dyadic':dyadic(maxrad(H)),'head_lower_intervals':matrix_bounds(H),'prefixes':rows})
        passed=all(len(p['prefixes'])==len(PREFIXES) and all(r['certified'] for r in p['prefixes']) for p in result)
        pack(out/'ordinary.json.gz',{'prepared_sha256':prepared_sha,'mass_exact':txt(mass),'parities':[matrix_bounds(x) for x in matrices]})
        pack(out/'joint.json.gz',{'schema':'NUMERIA.P93V95A.PILOT200.1','prepared_sha256':prepared_sha,'ordinary_sha256':sha(out/'ordinary.json.gz'),
             'modes':M,'rank':RANK,'bits':BITS,'parities':result,'pilot200_certified':passed,
             'pilot400_certified':False,'crossing_certified':False,'global_riemann_hypothesis_certified':False})
        print('pilot200_certified',passed,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest='command',required=True)
    x=sub.add_parser('prepare')
    for key in ('v93a','v94','v94a','out'):x.add_argument('--'+key,type=Path,required=True)
    x=sub.add_parser('ordinary');x.add_argument('--prepared',type=Path,required=True);x.add_argument('--out',type=Path,required=True);x.add_argument('--index',type=int,required=True)
    x=sub.add_parser('assemble')
    for key in ('prepared','shards','v94','out'):x.add_argument('--'+key,type=Path,required=True)
    args=p.parse_args();{'prepare':prepare,'ordinary':ordinary,'assemble':assemble}[args.command](args)
