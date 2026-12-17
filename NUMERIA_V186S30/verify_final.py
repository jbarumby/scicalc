"""Replay current real K400 -> Schur250 and both exact frozen congruences.
No numpy or candidate search is needed for verification.
"""
import argparse,gzip,json,sys
from fractions import Fraction as F
from pathlib import Path
from assemble_real import S,need,pin,dump
def verify(root,results,out):
    s24=root/'NUMERIA_V186S24';sys.path.insert(0,str(root/'NUMERIA_V186S26'))
    from two_level import PINS24,row_floor,reduce
    data=[]
    for p in (0,1):
        rec=json.loads((results/f'RESULT_P{p}.json').read_text())
        kd=json.loads(gzip.decompress(pin(results/f'K400_P{p}.json.gz',rec['K400_sha256'])))
        rd=json.loads(gzip.decompress(pin(results/f'SCHUR250_P{p}.json.gz',rec['schur250_sha256'])))
        wd=json.loads(gzip.decompress(pin(results/f'W250_P{p}.json.gz',rec['witness250_sha256'])))
        prev=json.loads(pin(s24/f'WITNESS_P{p}.json',PINS24[p]))
        need(kd['schema']=='NUMERIA.V186S30.K400.J400.1' and kd['bits']==768 and wd['W_bits']==40,'schema')
        need(all(x['parity']==p for x in (rec,kd,rd,wd,prev)),'parity')
        need(rd['K400_sha256']==rec['K400_sha256'] and wd['R_sha256']==rec['schur250_sha256'],'lineage')
        K=kd['K'];need(len(K)==400 and len(prev['W'])==150 and len(wd['W'])==250,'dimensions')
        red,g=reduce(K,prev['W'])
        need([list(map(list,row)) for row in red]==rd['R'],'exact reduced enclosure')
        f=row_floor(red,wd['W']);need(g>0 and f>0,'floors positive')
        gf,ff=F(g,S*(1<<80)),F(f,S*(1<<80))
        need(gf==F(rd['head_floor_exact'])==F(rec['W150_on_current_K150_floor_exact']) and ff==F(wd['floor_exact'])==F(rec['schur250_floor_exact']),'floor pins')
        need(kd['analytic_debits_extended_to_N1000_certified'] is False,'conditional scope')
        data.append({'parity':p,'head150_floor_exact':str(gf),'schur250_floor_exact':str(ff),'K400_sha256':rec['K400_sha256'],'exact_reduced_enclosure_reproduced':True,'W250_sha256':rec['witness250_sha256'],'conditional_positive':True})
        print(p,'PASS',float(gf),float(ff),flush=True)
    dump(out,{'schema':'NUMERIA.V186S30.REPLAY.1','parities':data,'conditional_finite_positive_both':True,'operator_identity_certified':False,'full_continuous_quadrature_certified':False,'L2_certified':False,'L3_certified':False,'RH_certified':False})
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('root',type=Path);a.add_argument('results',type=Path);a.add_argument('out',type=Path);v=a.parse_args();verify(v.root.resolve(),v.results.resolve(),v.out.resolve())
