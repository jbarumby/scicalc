"""Replay inherited analytic budgets and weighted panel trace proof."""
from NUMERIA_P93V62.audit import audit as base_audit
from NUMERIA_P93V57.budget import check
from .panel_budget import run
from .debit import derive

def audit(data,table):
    base=base_audit(data,table)
    p=run(data['chord_proof'])
    check(p==data['panel_proof'] and derive(data,data['chord_proof'],p)==data['panel_debit'],'panel replay')
    return {'schema':'NUMERIA.P93V63.AUDIT.1','base_analytic':base,'panel_proof':p,'debit':data['panel_debit'],'crossing_certified':False}
