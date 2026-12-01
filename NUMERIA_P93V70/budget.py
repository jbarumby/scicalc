"""Analytic V69 Loewner upgrade, bound to the replayed V65 plan."""
from fractions import Fraction as F
from math import factorial
from NUMERIA_P93V68.localize import read,groups,check,SHA
from NUMERIA_P93V69.phase import WIDTH
C=F(143,100)
def derive(data,proof,table):
    check(data['schema']=='NUMERIA.P93V65.PLAN.1' and data['cut']==3230 and data['localization']==600,'V65 plan')
    check(data['table_sha256']==proof['table_sha256']==SHA and data['spectral_certificate']['status']=='certified','certified table')
    check(F(1416606,10**6)<F(data['width_exact'])<F(1417,1000),'sinc width enclosure')
    check(proof['schema']=='NUMERIA.P93V70.SIGNED_BLOCKS.1' and F(data['width_exact'])==WIDTH,'signed width binding')
    row=proof
    check(row['blocks']==1484 and row['cell_count']==11719 and row['largest_block']==18 and F(row['c_exact'])<C,'signed Schur cap')
    # Check that original localized debit is unchanged cell by cell.
    expected={}
    for l,r,m,k in groups(read(table),1):
        expected[l]=expected.get(l,0)-k*m;expected[r]=expected.get(r,0)+k*m
    actual={F(t):F(w) for t,w in data['deficit_endpoints']}
    check(actual=={F(t,16):F(w,10**6) for t,w in expected.items() if w},'unchanged localized Gram')
    old_c=F(data['c']);old_mu=F(data['tail_floor']);shift=old_c-C
    check(old_c==F(149,100) and old_mu==F(509999999999,10**12) and shift>0,'old floor')
    mu=old_mu+shift;ratio=old_mu/mu
    weights=data['optimized_weights'];debit=data['optimized_debit']
    gamma=F(weights['gamma_upper']);eps=F(weights['epsilon_upper']);norm=3200000
    w_e=F(weights['outer_weights_new'][8]);w_p=F(weights['outer_weights_new'][7])
    check(0<ratio<1 and min(w_e,w_p)>0,'ratio and weights')
    edge=gamma+gamma**2*norm/(mu*w_e)
    scalar_pole=F(48,factorial(6460))**2/w_p
    check(edge<=F(weights['edge_total_upper']) and eps+scalar_pole/mu<=eps+scalar_pole/old_mu,'edge and pole dominance')
    return {'schema':'NUMERIA.P93V70.BUDGET.1','scope':'conditional on replayed V65 and refined Schur proof; no finite head certificate',
        'cut':3230,'table_sha256':SHA,'c':str(C),'exact_c_upper':row['c_exact'],'old_c':str(old_c),'reserve':str(2-C),
        'tail_floor':str(mu),'old_tail_floor':str(old_mu),'floor_shift':str(shift),'cross_ratio':str(ratio),
        'last_uniform_upper':str(F(weights['new_max_absolute'])*ratio),'last_uniform_display':float(F(weights['new_max_absolute'])*ratio),
        'constant_endpoints':[[t,str(F(w)*ratio)] for t,w in debit['constant_endpoints']],
        'signed_linear_by_panel':{t:str(F(w)*ratio) for t,w in debit['signed_linear_by_panel'].items()},
        'extra_GL120_entry_error_exact':str(F(debit['extra_GL120_entry_error_exact'])*ratio),
        'edge_total_upper':str(edge),'scalar_descriptor':{'epsilon':str(eps),'factorial_argument':6460,'numerator':48**2*1024,'tail_floor':str(mu)},
        'diagonal_refund_from_mode_index':600,'diagonal_refund':str(shift),'dominates_v65_at_fixed_cut':True,'dominates_v69_at_fixed_cut':True,'crossing_certified':False}
