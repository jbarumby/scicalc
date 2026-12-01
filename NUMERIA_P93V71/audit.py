"""Independent replay of V65 inputs and the V70 signed localization proof."""
from NUMERIA_P93V65.audit import audit as base_audit
from NUMERIA_P93V70.block_cert import run
from NUMERIA_P93V70.budget import derive
from NUMERIA_P93V57.budget import check
def base(data):
    return {**{k:v for k,v in data.items() if k not in ('block_proof','block_budget')},'schema':'NUMERIA.P93V65.PLAN.1'}
def audit(data,table):
    check(data['schema']=='NUMERIA.P93V71.PLAN.1','plan schema')
    d=base(data);a=base_audit(d,table)
    p=run(table)
    check(p==data['block_proof'] and derive(d,p,table)==data['block_budget'],'exact signed localization replay')
    return {'schema':'NUMERIA.P93V71.AUDIT.1','base_analytic':a,'signed_localization':p,'budget':data['block_budget'],'analytic_premises_passed':True,'crossing_certified':False}
