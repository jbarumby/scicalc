"""Stable exceptional debit: propagate Hilbert errors after signed products."""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
from flint import arb,arb_mat,ctx
import NUMERIA_P93V88.gram as G
from NUMERIA_P93V89 import exceptional as X
from NUMERIA_P93V89 import reduced as R
from NUMERIA_P93V89.provenance import read_gram,enclosure
from NUMERIA_P93V85.prime23 import ball,check
from NUMERIA_P93V87.moment_budget import ETA
from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V90.joint import sym
from NUMERIA_P93V92.exact_decimal import fraction_to_text
ROOT=Path(__file__).resolve().parents[1]
V89=ROOT/'NUMERIA_P93V89'
BITS=768
ORIGINAL_ERROR=G.interpolation_error

def load(path):return json.loads(path.read_text())
def setup(n):
    check(n in (40,64),'node comparison')
    G.NODES=X.NODES=n
    G.BITS=BITS
    G.interpolation_error=lambda a,l,m,j,n=n: ORIGINAL_ERROR(a,l,m,j,n)

def frob(m):
    return sum((abs(x).upper()**2 for x in m.entries()),arb(0)).sqrt().upper()

def maxrad(m):return max(x.rad() for x in m.entries()).upper()

def add_error(m,e):
    return sym(m+arb_mat(m.nrows(),m.ncols(),[arb(0,e.upper())]*(m.nrows()*m.ncols())))

def stable_bounds(d,delta,e):
    # D exact PSD, D0 signed atom operator, ||D-D0||<=delta,
    # U exact isometry, U0 approximated by atom sums, ||U-U0||<=e.
    direct=(delta+(d+delta)*(2*e+e*e)).upper()
    action=(delta+(d+delta)*e).upper()
    # Q=I-P600-UU*, Q0=I-P600-U0U0*.
    # ||Q-Q0||<=2e+e², ||D0 U0||<=d+action.
    completion=((2*d+action)*action+(d+action)**2*(2*e+e*e)).upper()
    return direct,completion

def calculate(n,out):
    setup(n)
    # Exact V88 source, unchanged measure. Fresh Gram uses explicit n-node remainder.
    report=G.run()
    old=read_gram()
    check(report['nodes_per_block']==n and report['both_gram_spaces_certified'],'fresh Gram')
    check(all(report[k]==old[k] for k in ('width_exact','table_sha256','blocks','moment_degree')),'same exact source')
    width,src=G.source()
    with ctx.workprec(BITS):
        for p,q in zip(report['parities'],old['parities'],strict=True):
            for a,b in zip(p['projected'],q['projected'],strict=True):
                check(a['removed_legendre_modes']==b['removed_legendre_modes'],'same projection')
                check(all(enclosure(x).overlaps(enclosure(y)) for row,other in zip(a['gram_intervals'],b['gram_intervals'],strict=True) for x,y in zip(row,other,strict=True)),'Gram overlap')
        a,nodes,errors,W,legs=X._kernel_geometry(width,src)
        _,density=X._densities(src)
        count=len(nodes)
        weights=[ball(w) for _,ws in density for w in ws]
        delta=ball(sum(X.interpolation_debit(width,s['right']-s['left'],mass) for s,(mass,_) in zip(src,density,strict=True))).upper()
        d=ball(F(load(ROOT/'NUMERIA_P93V87'/'moment_budget.json')['refined_exceptional_combined_norm_upper_exact'])).upper()
        result=[]
        previous=load(V89/'exceptional.json')['block_68_refinement']['parities']
        for p in (0,1):
            gram,inv=X._archive_cholesky(report,p)
            K=arb_mat(count,count)
            for i,t in enumerate(nodes):
                for j,u in enumerate(nodes[:i+1]):K[i,j]=K[j,i]=G.sample_kernel(a,t,u,p)
            J=sym(K-legs[p]*legs[p].transpose())
            # U0 = Q600 W_atoms L^-T, not exactly orthonormal.
            # No atomwise Hilbert error is inflated by signed weights.
            errvec=inv*arb_mat(12,1,[arb(0,v.upper()) for v in errors])
            e=frob(errvec)
            V=inv*(W*J)
            M=arb_mat(12,count,[V[i,j]*weights[j] for i in range(12) for j in range(count)])
            direct=sym(M*V.transpose())
            # Complete products before subtraction of the projected part.
            acted=sym(M*J*M.transpose())
            completion=sym(acted-direct*direct)
            # J already removes P600, subtracting U0U0* completes Q0.
            ed,ec=stable_bounds(d,delta,e)
            full=add_error(sym(direct+ball(1/ETA)*completion),(ed+ball(1/ETA)*ec).upper())
            # Cross-check entrywise against certified V89, same exact U and D.
            prior=X.unpack_matrix(previous[p]['debit_dyadic_intervals'])
            check(all(x.overlaps(y) for x,y in zip(full.entries(),prior.entries(),strict=True)),'V89 debit overlap')
            # The intersection is an enclosure of the same exact component.
            full=sym(arb_mat(12,12,[x.intersection(y) for x,y in zip(full.entries(),prior.entries(),strict=True)]))
            record={'parity':p,'debit_dyadic_intervals':G.matrix_bounds(full),
                    'direct_dyadic_intervals':G.matrix_bounds(add_error(direct,ed)),
                    'completion_dyadic_intervals':G.matrix_bounds(add_error(completion,ec)),
                    'gram_radius_upper_dyadic':dyadic(maxrad(gram)),
                    'inverse_cholesky_radius_upper_dyadic':dyadic(maxrad(inv)),
                    'direction_operator_error_upper_dyadic':dyadic(e),
                    'atom_operator_error_upper_dyadic':dyadic(delta),
                    'direct_error_upper_dyadic':dyadic(ed),
                    'completion_error_upper_dyadic':dyadic(ec),
                    'unperturbed_direct_radius_upper_dyadic':dyadic(maxrad(direct)),
                    'unperturbed_completion_radius_upper_dyadic':dyadic(maxrad(completion)),
                    'final_debit_radius_upper_dyadic':dyadic(maxrad(full)),
                    'historical_debit_radius_upper_dyadic':dyadic(maxrad(prior)),
                    'historical_overlap_verified':True}
            result.append(record)
            print(json.dumps({'nodes':n,'parity':p,'direction_error':float(e),'atom_error':float(delta),
                              'direct_radius':float(maxrad(direct)),'completion_radius':float(maxrad(completion)),
                              'final_radius':float(maxrad(full)),'old_radius':float(maxrad(prior))}),flush=True)
        ordinary=load(V89/'ordinary.json');low=load(V89/'low_couplings.json')
        reduced=R._case(ordinary,result,low,outer_schur=R.decode(low['conditional_outer_schur_debit_upper_dyadic']))
        for row in reduced:print(json.dumps({'nodes':n,'parity':row['parity'],'reduced':row['lower_form_test']['certified'],'floor':row['lower_form_test'].get('floor_lower_exact')}),flush=True)
    rec={'schema':'NUMERIA.P93V93A.STABLE_EXCEPTIONAL.1','nodes':n,'bits':BITS,'width_exact':fraction_to_text(width),
         'source_errors_exact':report['source_interpolation_errors_exact'],
         'parities':result,'reduced_head':reduced,'both_reduced_certified':all(r['lower_form_test']['certified'] for r in reduced),
         'joint_head_certified':False,'crossing_certified':False}
    (out/f'stable-{n}.json').write_text(json.dumps(rec,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True)
    args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    for n in (40,64):calculate(n,args.out)
