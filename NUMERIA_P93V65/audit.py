"""Recompute V63 premises then the exact optimized weights and debits."""
from NUMERIA_P93V63.audit import audit as base_audit
from NUMERIA_P93V57.budget import check
from .optimize import optimize
from .debit import derive

def audit(data,table):
    base=base_audit(data,table)
    proof=optimize(data['chord_proof'],data['panel_proof'])
    check(proof==data['optimized_weights'] and derive(data,proof)==data['optimized_debit'],'optimized plan replay')
    return {'schema':'NUMERIA.P93V65.AUDIT.1','base_analytic':base,'optimized_weights':proof,'optimized_debit':data['optimized_debit'],'crossing_certified':False}
