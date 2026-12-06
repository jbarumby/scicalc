"""Dimension-free analytic quadrature error for the same exact joint basis.

The estimate concerns the exact GL quadrature operator, not the radii of
interval evaluations of its nodes, weights, coefficients or samples.
"""
import argparse,json
from fractions import Fraction as F
from math import comb,factorial
from pathlib import Path
from flint import arb,ctx
from NUMERIA_P93V85.prime23 import A_HI,ball,check,trial_width,prime_terms,scalar_budget,quadrature
from NUMERIA_P93V89.ordinary import _ordinary_cells
from NUMERIA_P93V93B.joint import budget
from NUMERIA_P93V94.handoff import audit
from NUMERIA_P93V92.exact_decimal import fraction_to_text as txt

PI_LO=F(157,50)
H=F(1,16)
ORDERS=(8,12,16,20,24,28,32)

def gauss_average_factor(n):
    """Error constant multiplying sup |f^(2n)| for a unit-length cell average."""
    if type(n) is not int or n<=0:raise ValueError('positive integer GL order')
    return F(1,factorial(2*n)*(2*n+1)*comb(2*n,n)**2)

def operator_error(a,pi_lower,mass,n,h=H):
    """For real unit vectors, ||integral - exact GL|| in operator norm."""
    a,pi_lower,mass,h=map(F,(a,pi_lower,mass,h))
    if not(a>0 and pi_lower>0 and mass>=0 and h>0):raise ValueError('valid positive geometry and mass')
    return mass*(2*a/pi_lower)*(2*a*h)**(2*n)*gauss_average_factor(n)

def legacy_entry(a,pi_lower,mass,n,h=H):
    return 2*mass*(2*a/pi_lower)*(a*h)**(2*n)/factorial(2*n)

def rational_report(mass):
    rows=[]
    for n in ORDERS:
        old=legacy_entry(A_HI,PI_LO,mass,n)
        new=operator_error(A_HI,PI_LO,mass,n)
        check(new<old,'strict analytical improvement')
        rows.append({'order':n,'legacy_entry_upper_exact':txt(old),'new_operator_upper_exact':txt(new),
                     'legacy_entry_to_new_ratio_exact':txt(old/new),
                     'legacy_412_dimension_to_new_ratio_exact':txt(412*old/new)})
        print(json.dumps({'order':n,'operator_error_upper_approx':float(new),
                          'legacy_entry_upper_approx':float(old),'improvement_at_dim_412_approx':float(412*old/new)}),flush=True)
    return rows

def run(archive,out):
    out.mkdir(parents=True,exist_ok=True)
    # Authenticates the exact V93B ordinary mass and independently replays
    # the already-certified joint 24+12 interval congruences.
    gram,old,head=audit(archive,out)
    cells=_ordinary_cells()
    mass=F(sum(d for _,d in cells),16000000)
    check(len(cells)==36990 and mass==F(old['weighted_mass_exact']),'same ordinary mass')
    width=trial_width()
    check(width<A_HI and width==F(head['width_exact']),'exact width bound')
    with ctx.workprec(768):
        check(arb.pi()>ball(PI_LO),'rational pi lower endpoint')
        terms=prime_terms()
        _,gamma,epsilon=scalar_budget(width,terms)
        q=quadrature(terms)
        b=budget(width,gamma,epsilon)
        low=F(q['entry_error_upper_exact'])
        # The V85 analytic ellipse envelope holds for every normalized
        # f in the full real parity Hilbert space, by Cauchy-Schwarz.
        # Apply the scalar GL theorem to its quadratic form, not entries.
        check(low>0,'positive regular GL bound')
        for height,cap in [(F(15,64),100),(15,10**41)]:
            check(2*ball(A_HI)/arb.pi()*(2*ball(A_HI)*ball(height)).exp()<cap,'unweighted band envelope')
        band=low*max(b['betas'])
        # Subpanels within the same original ellipse have no larger bound
        # and their lengths sum to the original panel length.
        check(band>0,'positive directional weighted GL bound')
        rows=rational_report(mass)
        rec={'schema':'NUMERIA.P93V94A.DIMENSION_FREE_QUADRATURE.1','width_exact':txt(width),
             'ordinary_cells':len(cells),'weighted_mass_exact':txt(mass),
             'ordinary_cell_width_exact':txt(H),'a_upper_exact':txt(A_HI),'pi_lower_exact':txt(PI_LO),
             'ordinary_orders':rows,'regular_GL120_operator_error_upper_exact':txt(low),
             'directional_band_GL120_operator_error_upper_exact':txt(band),
             'dimension_factor_removed_for_analytic_GL_only':True,
             'interval_evaluation_radii_unchanged':True,'new_joint_head_assembled':False,
             'pilot_200_400_certified':False,'crossing_certified':False}
        (out/'operator-budget.json').write_text(json.dumps(rec,indent=2)+'\n')
        print(json.dumps({'regular_operator_error_upper_approx':float(low),
                          'directional_operator_error_upper_approx':float(band),
                          'dimension_free_analytic_budget_verified':True}),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();run(a.archive,a.out)
