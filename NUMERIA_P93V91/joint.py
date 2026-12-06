"""Signed ordinary mixed entries and small joint-head Schur preflight for 23.

The location projection is always P600 + U600 U600*, independent of prefix.
No 200/400 pilot or full crossing claim. A failed gate is inconclusive.
"""
import argparse,hashlib,json
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from flint import acb,arb,arb_mat,ctx
from NUMERIA_P93V40.bessel_energy import bessels_at_point
from NUMERIA_P93V40.edge_sinc import endpoint_coefficients
from NUMERIA_P93V40.precondition import certify_by_congruence
from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V85.prime23 import ball,check,prime_terms,scalar_budget,quadrature,PANELS,OMEGA
from NUMERIA_P93V87.moment_budget import ETA
from NUMERIA_P93V88.gram import source,identity,matrix_bounds,sample_kernel
from NUMERIA_P93V89 import ordinary as O,exceptional as X,low_couplings as K
from NUMERIA_P93V89.provenance import read_gram
from NUMERIA_P93V89.basis import projection,decode
from NUMERIA_P93V89.reduced import symmetric
import NUMERIA_P93V88.gram as G
from .upgrade import refined_gram,configure,overlap_check
from NUMERIA_P93V92.loss_budget import scalar_loss_ledger

ROOT=Path(__file__).resolve().parents[1]
V89=ROOT/'NUMERIA_P93V89'
BITS=768
MAX_MODES=24
ORDER=12
PREFIXES=(4,8,12,16,20,24)
RANK=12

def load(name):
    return json.loads((V89/name).read_text())
def sym(m):
    for i in range(m.nrows()):
        for j in range(i):
            m[i,j]=m[j,i]=m[i,j].intersection(m[j,i])
    check(all(x.is_finite() for x in m.entries()),'finite symmetric enclosure')
    return m

def block(m,r0,r1,c0,c1):
    return arb_mat(r1-r0,c1-c0,[m[i,j] for i in range(r0,r1) for j in range(c0,c1)])

def join(A,C,B):
    m=A.nrows();d=B.nrows()
    check(A.ncols()==m and B.ncols()==d and C.nrows()==m and C.ncols()==d,'joint shape')
    H=arb_mat(m+d,m+d)
    for i in range(m):
        for j in range(m):H[i,j]=A[i,j]
        for j in range(d):H[i,m+j]=H[m+j,i]=C[i,j]
    for i in range(d):
        for j in range(d):H[m+i,m+j]=B[i,j]
    return H

def bessel_row(a,t,m):
    x=a*t
    values=bessels_at_point(x.mid(),2*m-1)
    error=arb(0,(x.rad()/2).upper())
    norms=[(-1)**(n//2)*(2*a*(2*n+1)/arb.pi()).sqrt() for n in range(2*m)]
    return [[norms[n]*(values[n]+error) for n in range(p,2*m,2)] for p in (0,1)]

def gl_error(a,mass,order):
    # Normalized vectors, product derivative order 2q <= (2a/pi)(2a)^(2q).
    # Both positive rules integrate the Taylor polynomial of degree 2q-1.
    return (2*(2*a/arb.pi())*(a/16)**(2*order)*ball(mass)/factorial(2*order)).upper()

class Accumulator:
    def __init__(self,size):
        self.n=size;self.matrices=[arb_mat(size,size),arb_mat(size,size)]
        self.rows=[[],[]];self.weighted=[[],[]]
    def add(self,p,row,scale):
        check(len(row)==self.n,'sample dimension')
        self.rows[p].extend(row);self.weighted[p].extend(scale*x for x in row)
    def flush(self):
        for p in (0,1):
            n=len(self.rows[p])//self.n
            if n:
                a=arb_mat(n,self.n,self.rows[p]);b=arb_mat(n,self.n,self.weighted[p])
                self.matrices[p]+=a.transpose()*b
                self.rows[p].clear();self.weighted[p].clear()
    def finish(self):
        self.flush()
        return [sym(m) for m in self.matrices]

def ordinary_joint(a,src,report,m):
    cells=O._ordinary_cells()
    check(len(cells)==36990,'all ordinary cells')
    check(1/(1-1200*1201/(a*4500)**2).sqrt()<ball(O.RICCATI_CAP),'Riccati range')
    prep=O._moment_data(a,src,report)
    nodes=[arb.legendre_p_root(ORDER,j,weight=True) for j in range(ORDER)]
    check(all(w>0 for _,w in nodes),'positive GL weights')
    acc=Accumulator(m+RANK)
    for index,(left,density) in enumerate(cells):
        mid=(arb(left)+arb(1)/2)/16
        mass=ball(F(density,16000000))
        for x,w in nodes:
            t=mid+x/32
            # Exact signed ordinary U600 response via the terminal recurrence.
            b,c=O._riccati_pair(a*t)
            response=O._responses(t,b,c,prep)
            legs=bessel_row(a,t,m)
            for p in (0,1):
                acc.add(p,legs[p]+response[p],mass*w/2)
        if index%64==63:acc.flush()
        if index%4096==4095:print('ordinary cells integrated',index+1,flush=True)
    matrices=acc.finish()
    total_mass=F(sum(d for _,d in cells),16000000)
    return matrices,gl_error(a,total_mass,ORDER),total_mass

def low_joint(a,width,src,report,m):
    # Uniform GL120 envelope from V85 applies to all normalized vectors.
    terms=prime_terms()
    groups,edges=K.prepare_groups(a,src,width)
    inverse=K.inverse_bases(report)
    nodes=[arb.legendre_p_root(120,j,weight=True) for j in range(120)]
    check(all(w>0 for _,w in nodes),'positive low GL weights')
    acc=Accumulator(m+RANK)
    for l,r in PANELS:
        mid,half=ball((l+r)/2),ball((r-l)/2)
        for x,w in nodes:
            t=mid+half*x
            symbol=acb(arb(1)/4,t/2).digamma().real-arb.pi().log()-2
            symbol-=sum((amp*(f*t).cos() for f,amp in terms),arb(0))
            response=K.evaluate(a,t,K.boundary_bessels(a,t),groups)
            legs=bessel_row(a,t,m)
            for p in (0,1):
                v=(inverse[p]*arb_mat(RANK,1,response[p])).entries()
                acc.add(p,legs[p]+list(v),half*w*symbol)
        acc.flush()
    entry=F(quadrature(terms)['entry_error_upper_exact'])
    return acc.finish(),entry,[list((inverse[p]*arb_mat(RANK,1,edges[p])).entries()) for p in (0,1)]

def exceptional_joint(width,src,report,m):
    # For interpolation of k_t⊗k_t, X.interpolation_debit is an operator
    # norm error, not just an entry error. Apply it before Qloc completion.
    a,nodes,errors,weights,samples=X._kernel_geometry(width,src)
    _,density=X._densities(src)
    q=len(nodes)
    dweights=[ball(w) for _,ws in density for w in ws]
    rem=ball(sum(X.interpolation_debit(width,s['right']-s['left'],mass)
                 for s,(mass,_) in zip(src,density,strict=True)))
    # V87 norm of the exceptional true operator; V89 density is dominated.
    bound=F(json.loads((ROOT/'NUMERIA_P93V87/moment_budget.json').read_text())['refined_exceptional_combined_norm_upper_exact'])
    check(bound>0,'positive exceptional norm cap')
    # ||D Q D - D0 Q D0|| <= rem*(2||D||+rem), since Q is a contraction.
    err=(rem+ball(1/ETA)*rem*(2*ball(bound)+rem)).upper()
    result=[]
    for p in (0,1):
        kernel=arb_mat(q,q)
        for i,t in enumerate(nodes):
            for j,u in enumerate(nodes[:i+1]):kernel[i,j]=kernel[j,i]=sample_kernel(a,t,u,p)
        projected=kernel-samples[p]*samples[p].transpose()
        raw=weights*projected
        hilbert=(2*a/arb.pi()).sqrt()
        raw=arb_mat(RANK,q,[raw[i,j]+arb(0,(hilbert*errors[i]).upper()) for i in range(RANK) for j in range(q)])
        _,inv=X._archive_cholesky(report,p)
        U=inv*raw
        # Qloc = I-P600-U600 U600*, evaluated at the same 120 atoms.
        Q=sym(projected-U.transpose()*U)
        V=arb_mat(m+RANK,q,[samples[p][j,i] if i<m else U[i-m,j] for i in range(m+RANK) for j in range(q)])
        WD=arb_mat(m+RANK,q,[V[i,j]*dweights[j] for i in range(m+RANK) for j in range(q)])
        total=sym(WD*V.transpose()+ball(1/ETA)*WD*Q*WD.transpose())
        result.append(total)
    return result,err

def gate(A,B,C):
    # Use true B's interval inverse, no midpoint inverse assumption.
    n=B.nrows()
    bp=certify_by_congruence(B,[n],F(0),absolute_bound=True)
    if bp['status']!='certified':
        return {'status':'inconclusive_moment_block','moment_gate':bp}
    Y=B.solve(C.transpose())
    debit=sym(C*Y)
    S=sym(A-debit)
    sp=certify_by_congruence(S,[A.nrows()],F(0),absolute_bound=True)
    return {'status':'certified' if sp['status']=='certified' else 'inconclusive_schur',
            'moment_gate':bp,'schur_gate':sp,'schur_intervals':matrix_bounds(S),
            'schur_debit_intervals':matrix_bounds(debit)}

def run(m,out):
    check(m in PREFIXES,'small preflight only; no pilot')
    out.mkdir(parents=True,exist_ok=True)
    configure()
    report=refined_gram(out)
    width,src=source()
    overlap_check(report,read_gram())
    check(F(report['width_exact'])==width,'V88 width')
    e=load('exceptional.json');low=load('low_couplings.json')
    check(e['block_68_refinement']['pointwise_dominated_by_v88'] is True and F(e['eta_exact'])==ETA
          and F(e['width_exact'])==F(low['width_exact'])==width,'same refined density and budget')
    with ctx.workprec(BITS):
        a=ball(width)
        ords,oerr,mass=ordinary_joint(a,src,report,m)
        # Export concrete signed mixed block before any later gate.
        ordinary_record={'schema':'NUMERIA.P93V91.SIGNED_ORDINARY.1','width_exact':str(width),
              'legendre_modes':m,'moment_rank':RANK,'removed_legendre_modes':600,
              'all_ordinary_cells':36990,'order':ORDER,'bits':BITS,'weighted_mass_exact':str(mass),
              'entry_error_upper_dyadic':dyadic(oerr),
              'parities':[{'parity':p,'mixed_quadrature_intervals':matrix_bounds(block(o,0,m,m,m+RANK)),
                  'full_mixed_entry_intervals':matrix_bounds(block(o,0,m,m,m+RANK)+arb_mat(m,RANK,[arb(0,oerr)]*(m*RANK))),
                  'ordinary_joint_quadrature_intervals':matrix_bounds(o)} for p,o in enumerate(ords)],
              'crossing_certified':False}
        (out/'ordinary-signed.json').write_text(json.dumps(ordinary_record,indent=2)+'\n')
        print('signed ordinary entries enclosed',flush=True)
        exc,xerr=exceptional_joint(width,src,report,m)
        regs,kerr,extra_edges=low_joint(a,width,src,report,m)
        _,gamma,epsilon=scalar_budget(width,prime_terms())
        outer=decode(low['conditional_outer_schur_debit_upper_dyadic'])
        edges=endpoint_coefficients(m,width=width,omega=OMEGA)
        z=a/2;scale=(arb.pi()/(2*z)).sqrt()
        poles=[scale*(2*a*(2*n+1)).sqrt()*z.bessel_i(arb(2*n+1)/2) for n in range(2*m)]
        # Omitted U pole tail: ||Q600 v||² <=16/(1200!)².
        # Pay both the omitted mixed block and U diagonal by one scalar.
        check(a.exp()<5,'pole norm')
        pole_tail=ball(F(16,factorial(1200)**2))
        pole_error=(4*(5*pole_tail).sqrt()+2*pole_tail).upper()
        result=[]
        for p in (0,1):
            edge=arb_mat(m+RANK,1,list(edges[p])+extra_edges[p])
            pole=arb_mat(m+RANK,1,poles[p::2]+[arb(0)]*RANK)
            # Uniform lower form: all quadrature/operator errors paid once.
            loss=((m+RANK)*(oerr+ball(kerr))+xerr+epsilon.upper()+ball(outer)+pole_error).upper()
            ledger=scalar_loss_ledger(m,RANK,oerr,ball(kerr),xerr,epsilon,ball(outer),pole_error)
            check(ledger['legacy_loss_upper_dyadic']==dyadic(loss),'loss ledger preserves legacy debit')
            H=sym(2*identity(m+RANK)+regs[p]-ords[p]-exc[p]
                    +2*(-1)**p*pole*pole.transpose()-gamma*edge*edge.transpose()-loss*identity(m+RANK))
            B=block(H,m,m+RANK,m,m+RANK)
            rows=[]
            for n in PREFIXES:
                if n>m:break
                A=block(H,0,n,0,n);C=block(H,0,n,m,m+RANK)
                r=gate(A,B,C);rows.append({'legendre_modes':n,**r})
                print(json.dumps({'parity':p,'legendre_modes':n,'schur_status':r['status']}),flush=True)
            result.append({'parity':p,'lower_form_loss_upper_dyadic':dyadic(loss),
                           'loss_source_ledger':ledger,
                           'head_lower_intervals':matrix_bounds(H),'prefixes':rows})
    rec={'schema':'NUMERIA.P93V91.SMALL_JOINT_SCHUR.1','width_exact':str(width),'bits':BITS,'legendre_modes':m,
         'moment_rank':RANK,'ordinary_signed_sha256':hashlib.sha256((out/'ordinary-signed.json').read_bytes()).hexdigest(),
         'parities':result,'refined_gram_sha256':hashlib.sha256((out/'refined-gram.json').read_bytes()).hexdigest(),
         'all_small_prefixes_certified':all(r['status']=='certified' for p in result for r in p['prefixes']),
         'pilot_200_400_certified':False,'crossing_certified':False,'global_riemann_hypothesis_certified':False}
    (out/'joint-schur.json').write_text(json.dumps(rec,indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--modes',type=int,choices=PREFIXES,default=MAX_MODES);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();run(a.modes,a.out)
