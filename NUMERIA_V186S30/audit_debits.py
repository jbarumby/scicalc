"""Rebind S14/S15/S16 debit arithmetic to the S30 inherited budgets.
The N=3600 far complement is intentionally retained. No claim about N=1000 tail.
"""
from pathlib import Path
from fractions import Fraction as F
import argparse,sys,json,os,shutil
from assemble_real import pin,need,h,dump
PINS={'S14':'38fb4077d2593810d7d10dd923b2f078342d2f4e12fc18570066ab2a53a1ed40','S15':'62d923769c0d9bb5889b8d03a2c14aeaeee66047389a29cae4e3c5e193411cc6','S16':'d5c137cc109cf406d437963357d065073da4fada3475c88279391287eccc8345'}
def main(root,out):
    import zipfile
    sys.set_int_max_str_digits(0)
    for n,sha in PINS.items():
        zpath=root/f'NUMERIA_V186{n}.zip';pin(zpath,sha)
        with zipfile.ZipFile(zpath) as z:
            for f in z.namelist():
                if not f.endswith('/'):need(z.read(f)==(root/f).read_bytes(),'archive member differs '+f)
    p16=root/'NUMERIA_V186S16';p15=root/'NUMERIA_V186S15';p14=root/'NUMERIA_V186S14';p20=root/'NUMERIA_V186S20'/'premises'
    for f in (p16/'sources').glob('s16_trace*.zip'):
        shutil.copyfile(f,root/f.name)
    os.environ['NUMERIA_ROOT']=str(root)
    sys.path[:0]=[str(p16),str(root/'NUMERIA_V186S24')]
    from audit import trace_gate
    trace=trace_gate()
    need(trace==json.loads(pin(p16/'TRACE_GATE.json','9e0231b258ea5a7c56c5b144407706d6766c2b511c9c15d30e49b6ada8109196')),'replay trace gate')
    tail=json.loads(pin(p14/'TAIL_GATE.json','0bc982ba699b2f4072e8a1f1977ec58fc92a887bef390b0260d0ed5a032a3492'))
    gate=json.loads(pin(p15/'DEBIT_GATE.json','8949fcadc0b59794326317e6ed61a814de0bd4ca3337ba5f17006dcf7ee05c4e'))
    far=json.loads(pin(p16/'TRANSFER.json','49f52c3c29297ac0e8a32d411da5abdc2210991c2fe7d7124bdf3be2aad172bb'))
    need((p16/'TRANSFER.json').read_bytes()==(p20/'S16_TRANSFER.json').read_bytes(),'transfer archive linkage')
    om=json.loads(pin(p20/'ANALYTIC_CANDIDATE.json','2744c236ce76801cfd2c95975f87536cc056bb1c08e1ddf2cfb1558671d419ad'))
    b=next(x for x in tail['band_debits'] if x['N']==3600)
    coeff=[F(x['debit_coefficient_exact']) for x in b['bands']]
    edge=F(b['edge_debit_coefficient_exact']);E=1+F(tail['GL_unweighted_operator_error_exact'])
    rows=[]
    for p in (0,1):
        nu=F(om['norm_squared_exact'][p]);d6=max(coeff[:6])*E*max(nu,1);de=edge*48000000*max(nu,1)
        d7=coeff[-1]*(F(trace['parities'][p]['trace_upper_exact'])+250)
        need(d6==F(gate['parities'][p]['first_six_upper_exact']) and de==F(gate['parities'][p]['edge_upper_exact']) and d7==F(trace['parities'][p]['last_band_debit_upper_exact']),'recomputed budgets')
        delta=d6+de+d7;need(delta==F(far['parities'][p]['total_additional_far_debit_upper_exact']),'far debit exactly')
        total=F(0);norm=F(om['norm_upper_exact'][p]);need(norm*norm>=nu,'norm bound')
        for group in om['groups']:
            l,u=map(F,group['range']);v=group['parities'][p];s=F(v['tail_squared_upper_exact']);dc=F(v['D_upper_exact']);cc=F(v['cross_upper_exact'])
            need(s>=0 and dc==22*(u-l)*s and cc>=0 and cc*cc>=(22*(u-l)*norm)**2*s,'omission debit')
            total+=cc+dc
        need(total==F(om['joint_upper_exact'][p])==F(far['parities'][p]['extended_discrete_omission_upper_exact']),'omitted sums')
        rows.append({'parity':p,'first_six':str(d6),'edge_far':str(de),'last_band':str(d7),'far_total':str(delta),'omitted_total':str(total),'N3600_far_budget_restricted_to_N1000_conditional':True,'N1000_far_complement_eliminated':False})
        print(p,'debits rebound',float(delta),float(total),flush=True)
    dump(out,{'schema':'NUMERIA.V186S30.DEBITS.1','trace_gate_replayed':True,'uniform_synthesis_debits_recomputed':True,'original_analytic_operator_identity_certified':False,'quadrature_error_envelope_independently_proved':False,'far_cut_used':3600,'finite_cut':1000,'parities':rows,'infinite_closure':False,'L2_certified':False,'L3_certified':False,'RH_certified':False})
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('root',type=Path);a.add_argument('out',type=Path);v=a.parse_args();main(v.root.resolve(),v.out.resolve())
