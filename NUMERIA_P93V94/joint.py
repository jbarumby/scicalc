"""Stable joint exceptional debit + directed outer Schur, small prefix only."""
import argparse,hashlib,json
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from zipfile import ZipFile
from flint import acb,arb,arb_mat,ctx
from NUMERIA_P93V40.edge_sinc import endpoint_coefficients
from NUMERIA_P93V40.precondition import certify_by_congruence
from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V85.prime23 import (ball,check,prime_terms,scalar_budget,quadrature,schur_budget,
    endpoint,PANELS,OMEGA,MODES,BANDS,SYMBOL_CAP,A_HI)
from NUMERIA_P93V87.moment_budget import ETA
from NUMERIA_P93V88.gram import identity,matrix_bounds,sample_kernel
from NUMERIA_P93V89 import exceptional as X,low_couplings as K
from NUMERIA_P93V89.provenance import read_gram,enclosure
from NUMERIA_P93V89.basis import decode
from NUMERIA_P93V91 import joint as J
from NUMERIA_P93V91.upgrade import overlap_check
from .nodes import source,configure,fresh_gram
from .handoff import audit as audit_v93b
from NUMERIA_P93V93B.joint import authenticate as authenticate_v93a
from NUMERIA_P93V93A.stable import stable_bounds,frob,maxrad
from NUMERIA_P93V92.exact_decimal import fraction_to_text as txt

ROOT=Path(__file__).resolve().parents[1]
SHA='e1c24bd03d1109787aff81db0a6c9196281086a1f4fbf0a44148ffb18656ff37'
RANK=12
BITS=768
M=64
PREFIXES=(24,32,40,48,56,64)
def read(path):return json.loads(Path(path).read_text())
def sym(x):return J.sym(x)
def unpack(rows):return arb_mat([[enclosure(x) for x in row] for row in rows])

def authenticate(path):
    raw=Path(path).read_bytes()
    check(hashlib.sha256(raw).hexdigest()==SHA,'V93A artifact transport identity')
    with ZipFile(path) as z:
        check(sorted(z.namelist())==['SHA256SUMS','replay.log','stable-40.json','stable-64.json'],'V93A member identity')
        data={name:z.read(name) for name in z.namelist()}
    manifest={}
    for line in data['SHA256SUMS'].decode('ascii').splitlines():
        h,p=line.split();p=p.removeprefix('./')
        check(p not in manifest,'duplicate manifest line');manifest[p]=h
    check(manifest=={name:hashlib.sha256(v).hexdigest() for name,v in data.items() if name!='SHA256SUMS'},'V93A manifest')
    report=json.loads(data['stable-64.json'])
    check(report['schema']=='NUMERIA.P93V93A.STABLE_EXCEPTIONAL.1' and report['nodes']==64 and report['bits']==BITS
          and report['both_reduced_certified'] is True,'V93A certified reduced basis')
    return report

def budget(width,gamma,epsilon):
    mom=read(ROOT/'NUMERIA_P93V87'/'moment_budget.json')
    cap=F(mom['trials'][-1]['global_exterior_cap_upper_exact'])
    check(F(mom['width_exact'])==width,'V87 exact width')
    # Q_final subset Q_3675; localization complement is larger than Q_final.
    old=schur_budget(endpoint(gamma),endpoint(epsilon),cap)
    mu=decode(old['tail_floor_lower_dyadic'])
    check(mu>0 and old['cut_per_parity']==MODES,'outer positive floor')
    rows=old['bands'];small=F(1,1024)
    check(sum(F(r['young_weight_exact']) for r in rows)+2*small==1,'Young partition')
    betas=[SYMBOL_CAP**2*F(r['concentration_upper_exact'])/(F(r['young_weight_exact'])*mu) for r in rows]
    pole=F(18)**2/(F(2)**(2*(2*MODES-1))*small*mu)
    edge=endpoint(gamma)**2*old['edge_evaluation_norm_squared_upper']/(small*mu)
    check(all(b>0 for b in betas) and pole>0 and edge>0,'positive directional terms')
    return {'mu':mu,'betas':betas,'pole':pole,'edge':edge,'cap':cap,'outer':old}

def split_panels():
    panels=[]
    for l,r in PANELS:
        points=[l,*[F(t) for t in BANDS[1:-1] if l<t<r],r]
        for a,b in zip(points[:-1],points[1:],strict=True):
            idx=next(i for i,(x,y) in enumerate(zip(BANDS[:-1],BANDS[1:],strict=True)) if x<=a<b<=y)
            panels.append((a,b,idx))
    check(panels[0][0]==0 and panels[-1][1]==BANDS[-1]
          and all(a[1]==b[0] for a,b in zip(panels[:-1],panels[1:],strict=True)),'complete band partition')
    return panels

def low_and_bands(a,width,src,report,m,b):
    terms=prime_terms();q=quadrature(terms)
    entry=F(q['entry_error_upper_exact'])
    # Unweighted transform product bound on E4: sqrt(2a/pi)^2 exp(2a|Im z|).
    # Near panel height<=15/64, far<=15. Existing V85 envelopes dominate.
    for height,cap in [(F(15,64),100),(15,10**41)]:
        check(2*a/arb.pi()*(2*a*ball(height)).exp()<cap,'unweighted band envelope')
    groups,edges=K.prepare_groups(a,src,width)
    inverse=K.inverse_bases(report)
    nodes=[arb.legendre_p_root(120,j,weight=True) for j in range(120)]
    check(all(w>0 for _,w in nodes),'positive GL120')
    reg=J.Accumulator(m+RANK)
    grams=[J.Accumulator(m+RANK) for _ in b['betas']]
    for l,r,i in split_panels():
        half=ball((r-l)/2);mid=ball((l+r)/2)
        for x,w in nodes:
            t=mid+half*x
            symbol=acb(arb(1)/4,t/2).digamma().real-arb.pi().log()-2
            symbol-=sum((amp*(f*t).cos() for f,amp in terms),arb(0))
            response=K.evaluate(a,t,K.boundary_bessels(a,t),groups)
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

def stable_joint(width,src,report,m,prior):
    a,nodes,errors,W,legs=X._kernel_geometry(width,src)
    _,density=X._densities(src);q=len(nodes)
    weights=[ball(w) for _,ws in density for w in ws]
    delta=ball(sum(X.interpolation_debit(width,s['right']-s['left'],mass) for s,(mass,_) in zip(src,density,strict=True))).upper()
    d=ball(F(read(ROOT/'NUMERIA_P93V87'/'moment_budget.json')['refined_exceptional_combined_norm_upper_exact'])).upper()
    result=[];loss=[];logs=[]
    for p in (0,1):
        gram,inv=X._archive_cholesky(report,p)
        K0=arb_mat(q,q)
        for i,t in enumerate(nodes):
            for j,u in enumerate(nodes[:i+1]):K0[i,j]=K0[j,i]=sample_kernel(a,t,u,p)
        S=sym(K0-legs[p]*legs[p].transpose())
        e=frob(inv*arb_mat(12,1,[arb(0,v.upper()) for v in errors]))
        U0=inv*(W*S)
        V=arb_mat(m+RANK,q,[legs[p][j,i] if i<m else U0[i-m,j] for i in range(m+RANK) for j in range(q)])
        WD=arb_mat(m+RANK,q,[V[i,j]*weights[j] for i in range(m+RANK) for j in range(q)])
        direct=sym(WD*V.transpose())
        action=WD*U0.transpose()
        completion=sym(WD*S*WD.transpose()-action*action.transpose())
        ed,ec=stable_bounds(d,delta,e)
        err=(ed+ball(1/ETA)*ec).upper()
        matrix=sym(direct+ball(1/ETA)*completion)
        # For exact orthonormal joint basis P_m + U, same perturbation
        # bounds as V93A: only U differs and ||joint U - joint U0||<=e.
        historic=unpack(prior['parities'][p]['debit_dyadic_intervals'])
        for i in range(RANK):
            for j in range(RANK):
                check((matrix[m+i,m+j]+arb(0,err)).overlaps(historic[i,j]),'stable joint moment overlap V93A')
        result.append(matrix);loss.append(err)
        log={'parity':p,'direct_radius_upper_dyadic':dyadic(maxrad(direct)),
             'completion_radius_upper_dyadic':dyadic(maxrad(completion)),
             'stable_exceptional_error_upper_dyadic':dyadic(err),
             'direction_error_upper_dyadic':dyadic(e),'moment_overlap_V93A':True}
        logs.append(log)
        print(json.dumps({'parity':p,'exceptional_radius':float(maxrad(matrix)),'exceptional_norm_error':float(err)}),flush=True)
    return result,loss,logs

def gate(H,m,n):
    ids=list(range(m,m+RANK))+list(range(n))
    joint=arb_mat(len(ids),len(ids),[H[i,j] for i in ids for j in ids])
    full=certify_by_congruence(joint,[len(ids)],F(0),absolute_bound=True)
    A=J.block(H,0,n,0,n);B=J.block(H,m,m+RANK,m,m+RANK);C=J.block(H,0,n,m,m+RANK)
    bp=certify_by_congruence(B,[RANK],F(0),absolute_bound=True)
    residual={'status':'inconclusive_moment_block'}
    if bp['status']=='certified':
        floor=decode(bp['prefixes'][-1]['absolute_margin_lower_dyadic'])
        check(floor>0,'moment floor')
        try:
            Y=B.mid().solve(C.transpose().mid()).mid()
            E=C.transpose()-B*Y
            # Exact identity; E^*B^-1E <= E^*E/floor in Loewner order.
            R=sym(C*Y+Y.transpose()*C.transpose()-Y.transpose()*B*Y+(E.transpose()*E)*ball(1/floor))
            S=sym(A-R)
            residual=certify_by_congruence(S,[n],F(0),absolute_bound=True)
        except (ArithmeticError,ValueError,ZeroDivisionError):
            residual={'status':'inconclusive_residual'}
    # Either a certified joint congruence or positive B and certified
    # sufficient Schur proves positivity of the exact lower form.
    try:direct=J.gate(A,B,C)
    except (ArithmeticError,ValueError,ZeroDivisionError):direct={'status':'inconclusive_interval_solve'}
    return {'legendre_modes':n,'joint_congruence':full,'moment_gate':bp,'residual_schur':residual,
            'interval_schur':direct,'certified':full['status']=='certified' or
                (bp['status']=='certified' and (residual['status']=='certified' or direct['status']=='certified'))}

def write(path,obj):Path(path).write_text(json.dumps(obj,indent=2)+'\n')
def run(archive,previous,out,m=M):
    check(m==M,'64-mode preflight only; no 200/400 pilot')
    out.mkdir(parents=True,exist_ok=True)
    prior=authenticate_v93a(archive)
    previous_gram,previous_ordinary,previous_head=audit_v93b(previous,out)
    configure()
    report=fresh_gram(out);overlap_check(report,read_gram());overlap_check(report,previous_gram)
    width,src=source();check(F(report['width_exact'])==F(prior['width_exact'])==width,'common width')
    with ctx.workprec(BITS):
        a=ball(width);_,gamma,epsilon=scalar_budget(width,prime_terms());b=budget(width,gamma,epsilon)
        exc,xerr,xlog=stable_joint(width,src,report,m,prior)
        regs,rs,kerr,rerr,extra_edges,grams=low_and_bands(a,width,src,report,m,b)
        # Save light components before the costly ordinary replay.
        write(out/'components.json',{'schema':'NUMERIA.P93V94.COMPONENTS.1',
              'width_exact':txt(width),'modes':m,'v93a_sha256':SHA,
              'mu_lower_exact':txt(b['mu']),'band_coefficients_exact':list(map(txt,b['betas'])),
              'outer_pole_scalar_exact':txt(b['pole']),'outer_edge_coefficient_exact':txt(b['edge']),
              'regular_entry_error_exact':txt(kerr),'directional_entry_error_exact':txt(rerr),
              'exceptional':xlog,'regular':[matrix_bounds(x) for x in regs],
              'band_grams':[[matrix_bounds(x) for x in pair] for pair in grams],
              'directional_low_debit':[matrix_bounds(x) for x in rs]})
        print('stable exceptional and directional outer bands enclosed',flush=True)
        ords,oerr,mass=J.ordinary_joint(a,src,report,m)
        # The historical and new quadratures enclose the same exact ordinary
        # operator after paying their respective analytic entry errors.
        previous_error=ball(decode(previous_ordinary['entry_error_upper_dyadic']))
        old_indices=list(range(24))+list(range(m,m+RANK))
        for p in (0,1):
            prev=unpack(previous_ordinary['parities'][p])
            check(prev.nrows()==prev.ncols()==36,'previous ordinary shape')
            for i,k in enumerate(old_indices):
                for j,l in enumerate(old_indices):
                    check((ords[p][k,l]+arb(0,oerr.upper())).overlaps(prev[i,j]+arb(0,previous_error.upper())),
                          'same exact ordinary compression')
        print('ordinary 24+12 overlap with V93B verified',flush=True)
        write(out/'ordinary-signed.json',{'schema':'NUMERIA.P93V94.ORDINARY.1','modes':m,'all_cells':36990,
            'entry_error_upper_dyadic':dyadic(oerr),'weighted_mass_exact':txt(mass),
            'parities':[matrix_bounds(x) for x in ords]})
        edges=endpoint_coefficients(m,width=width,omega=OMEGA)
        z=a/2;scale=(arb.pi()/(2*z)).sqrt()
        poles=[scale*(2*a*(2*n+1)).sqrt()*z.bessel_i(arb(2*n+1)/2) for n in range(2*m)]
        check(a.exp()<5,'pole norm')
        tail=ball(F(16,factorial(1200)**2))
        pole_error=(4*(5*tail).sqrt()+2*tail).upper()
        reports=[]
        for p in (0,1):
            edge=arb_mat(m+RANK,1,list(edges[p])+extra_edges[p])
            pole=arb_mat(m+RANK,1,poles[p::2]+[arb(0)]*RANK)
            loss=((m+RANK)*(oerr+ball(kerr)+ball(rerr))+xerr[p]+epsilon+ball(b['pole'])+pole_error).upper()
            H=sym(2*identity(m+RANK)+regs[p]-ords[p]-exc[p]-rs[p]
                    +2*(-1)**p*pole*pole.transpose()-(gamma+ball(b['edge']))*edge*edge.transpose()-loss*identity(m+RANK))
            # This replaces old scalar outer debit, not subtracting both.
            prefix=[gate(H,m,n) for n in PREFIXES]
            for r in prefix:print(json.dumps({'parity':p,'modes':r['legendre_modes'],'certified':r['certified'],
                 'direct':r['joint_congruence']['status'],'residual_schur':r['residual_schur']['status']}),flush=True)
            reports.append({'parity':p,'scalar_loss_upper_dyadic':dyadic(loss),
                     'ordinary_radius_upper_dyadic':dyadic(maxrad(ords[p])),
                     'regular_radius_upper_dyadic':dyadic(maxrad(regs[p])),
                     'directional_radius_upper_dyadic':dyadic(maxrad(rs[p])),
                     'head_radius_upper_dyadic':dyadic(maxrad(H)),
                     'head_lower_intervals':matrix_bounds(H),'prefixes':prefix})
    write(out/'joint-schur.json',{'schema':'NUMERIA.P93V94.DIRECTIONAL_JOINT.1','width_exact':txt(width),'modes':m,
          'moment_rank':RANK,'bits':BITS,'parities':reports,'v93b_handoff_sha256':hashlib.sha256((out/'handoff.json').read_bytes()).hexdigest(),'all_small_prefixes_certified':all(r['certified'] for p in reports for r in p['prefixes']),
          'components_sha256':hashlib.sha256((out/'components.json').read_bytes()).hexdigest(),
          'ordinary_sha256':hashlib.sha256((out/'ordinary-signed.json').read_bytes()).hexdigest(),
          'pilot_200_400_certified':False,'crossing_certified':False,'global_riemann_hypothesis_certified':False})

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,required=True);p.add_argument('--previous',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();run(a.archive,a.previous,a.out)
