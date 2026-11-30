"""Audit the unchanged V61 budget and recompute the local chords."""
from NUMERIA_P93V61.audit import audit as base_audit
from NUMERIA_P93V57.budget import check
from .chords import run
from .debit import derive

def audit(data,table):
    base=base_audit(data,table)
    proof=run(table)
    check(data['chord_proof']==proof and data['chord_debit']==derive(data,proof),'local chord replay')
    return {'schema':'NUMERIA.P93V62.AUDIT.1','base_analytic':base,'chord_proof':proof,'debit':data['chord_debit'],'crossing_certified':False}
