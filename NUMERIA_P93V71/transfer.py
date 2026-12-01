"""Authenticated V65 prefix -> V70/V71 head by directed debit differences."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json
from flint import arb,arb_mat
from NUMERIA_P93V57.budget import check
from NUMERIA_P93V65.progress import context as context65,certify,LABELS
from NUMERIA_P93V65.debit import scalar_value
from NUMERIA_P93V67.transfer import correction
from NUMERIA_P93V55_ADAPTIVE.checkpoint import load_checkpoint
from NUMERIA_P93V40.directional_join import _symmetric
from NUMERIA_P93V40.prefix import _head_digest
from .model import ball,CUT,LOCALIZATION
from .audit import base

def scalar70(d):
    check(d['factorial_argument']==6460 and d['numerator']==48**2*1024,'pole descriptor')
    return F(d['epsilon'])+F(d['numerator'],factorial(6460)**2)/F(d['tail_floor'])

def diff_spec(old,new):
    check(old==base(new),'identical V65 base plan')
    b=new['block_budget'];q=F(b['cross_ratio']);f=1-q
    check(0<q<1 and q==F(old['tail_floor'])/F(b['tail_floor']),'cross scaling')
    d=old['optimized_debit']
    const=[[t,str(F(w)*f)] for t,w in d['constant_endpoints']]
    linear={t:str(-F(w)*f) for t,w in d['signed_linear_by_panel'].items()}
    err=F(d['extra_GL120_entry_error_exact'])*f
    check(b['constant_endpoints']==[[t,str(F(w)*q)] for t,w in d['constant_endpoints']]
          and b['signed_linear_by_panel']=={t:str(F(w)*q) for t,w in d['signed_linear_by_panel'].items()}
          and F(b['extra_GL120_entry_error_exact'])==F(d['extra_GL120_entry_error_exact'])*q,'exact debit implementation')
    scalar=scalar_value(old['optimized_weights'])-scalar70(b['scalar_descriptor'])
    edge=F(old['optimized_weights']['edge_total_upper'])-F(b['edge_total_upper'])
    shift=F(old['c'])-F(b['c'])
    check(scalar>=0 and edge>=0 and shift==F(3,50) and shift==F(b['diagonal_refund']) and b['diagonal_refund_from_mode_index']==LOCALIZATION,'nonnegative correction')
    return {'constant_endpoints':const,'linear_by_panel':linear,'delta_GL_error':str(err),'edge_difference':str(edge),
        'scalar_difference_positive':scalar>0,'diagonal_refund':str(shift),'diagonal_refund_from_mode_index':LOCALIZATION,
        'cross_ratio':str(q),'dominance_verified':True},scalar

def upgrade(data,source_plan,source_transfer,checkpoint,expected,n,bits):
    old=json.loads(Path(source_plan).read_text());record=json.loads(Path(source_transfer).read_text());cp=record['checkpoint']
    check(record['schema']=='NUMERIA.P93V67.TRANSFER.1' and record['direct_recertified'] is True and record['modes']==n and record['bits']==bits,'source transfer')
    check(cp['file']==Path(checkpoint).name and cp['data_sha256']==expected and cp['context']==context65(old,n,bits),'authenticated source context')
    rows=record['new_sectors']
    check(len(rows)==2 and [x['parity'] for x in rows]==[0,1] and all(x['dimension']==n and x['status']=='certified' for x in rows),'source parities')
    spec,scalar=diff_spec(old,data)
    mats,actual=load_checkpoint(checkpoint,context=cp['context'],shapes={x:(n,n) for x in LABELS},symmetric=LABELS,expected_sha256=expected)
    heads=tuple(mats[x] for x in LABELS)
    prior=certify(heads);check(all(x['status']=='certified' for x in prior),'source recertification')
    # V67 correction integrates -linear*s, hence the negated linear map above.
    delta=correction(n,data,spec,scalar)
    for h in delta:
        for i in range(LOCALIZATION,n):h[i,i]+=ball(spec['diagonal_refund'])
    upgraded=tuple(_symmetric(h+d) for h,d in zip(heads,delta,strict=True))
    new_rows=certify(upgraded)
    result={'schema':'NUMERIA.P93V71.TRANSFER.1','modes':n,'bits':bits,'source_checkpoint_data_sha256':actual,
            'difference':spec,'old_sectors':prior,'new_sectors':new_rows,'difference_matrix_sha256':[_head_digest(x) for x in delta],
            'direct_recertified':all(x['status']=='certified' for x in new_rows),'crossing_certified':False}
    check(result['direct_recertified'],'upgraded head recertification')
    return upgraded,new_rows,result
