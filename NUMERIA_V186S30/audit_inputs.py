"""Independent preflight audit: pinned archives, members, budgets, raw sums."""
from pathlib import Path
from fractions import Fraction as F
import argparse,zipfile,hashlib,json,gzip,sys
from assemble_real import PKG,BLOCKS,FACTOR,R,GEO,JHASH,need,pin,h
def main(root,anc,out):
    sys.set_int_max_str_digits(0)
    archives={}
    for name,sha in PKG.items():
        p=anc/f'NUMERIA_V186{name}.zip';pin(p,sha)
        with zipfile.ZipFile(p) as z:
            members=[x for x in z.namelist() if not x.endswith('/')]
            files={}
            for x in members:
                rel=Path(x)
                need(not rel.is_absolute() and '..' not in rel.parts,'unsafe member')
                dest=root/rel
                # The archive has a top-level NUMERIA_V186Sxx directory.
                need(dest.is_file(),'missing '+x)
                bh=h(z.read(x));need(h(dest.read_bytes())==bh,'changed '+x)
                files[x]=bh
            archives[name]={'sha256':sha,'members_verified':len(files)}
    p20=root/'NUMERIA_V186S20'/'premises';p24=root/'NUMERIA_V186S24'
    r=json.loads((p24/'RECEIPT.json').read_text())
    res=[]
    for p in (0,1):
        st=json.loads(gzip.decompress(pin(p24/f'SCHUR_P{p}.transform.json.gz',r['stage_pins'][p]['transform'])))
        pins=st['source_pins']
        def premise(path,key):return json.loads(pin(p20/path,pins[key]))
        om=premise('ANALYTIC_CANDIDATE.json','om');far=premise('S16_TRANSFER.json','far');geo=premise('GEOMETRY_AUDIT.json','geo');head=premise(f'HEAD_P{p}.json',f'head{p}')
        need(F(far['parities'][p]['extended_discrete_omission_upper_exact'])==F(om['joint_upper_exact'][p]),'no duplicate analytic omission')
        e=F(om['joint_upper_exact'][p])+F(1,10**11)+F(1,10**214)+F(far['parities'][p]['total_additional_far_debit_upper_exact'])
        for key,v in [('gamma',head['head_floor_exact']),('nu',head['factor_frobenius_squared_exact']),('c',geo['parities'][p]['scalar_coefficient_exact']),('e',e)]:
            need(F(st[key+'_exact'])==F(v),'budget '+key)
        need(head['factor_sha256']==om['candidate_factor_sha256']==R,'head and omission factor')
        need(geo['edge_upper_lt_1e_minus_11'] and geo['edge_source_replayed_CI'],'edge')
        for k,sha in zip('BD',BLOCKS[p]):
            a=pin(root/'codex'/f'p{p}-{k}.nmrd1.gz',sha)
            b=pin(root/'s29'/'consolidated'/f'RAW1000_{p}_{k}.bin.gz',sha)
            need(a==b,'independent sums differ')
        res.append({'parity':p,'exact_budget_match':True,'e_decimal_display':float(e),'four_budget_sources_hash_verified':True,'analytic_extension_certified':False,'S27C_S29_both_blocks_byte_identical':True})
    pin(root/'NUMERIA_V186S27C_DADOS.zip','56289bd84623e309b797778d49a8220098b3adcedbaae9fdbe2e794586989454')
    pin(root/'S29_sums.zip','09e5357408eaeaa55ab2b84ac6160b9a4d21769c57b72f4aaa842bc7fe660aac')
    for filename,transport,member,memhash in [('v108_candidate_actions.zip',FACTOR,'v108-reusable-congruence.json.gz',R),('J3600.zip',GEO,'J3600.json',JHASH)]:
        pin(root/filename,transport)
        with zipfile.ZipFile(root/filename) as z:need(h(z.read(member))==memhash,'member hash')
    data={'archive_members':archives,'exact_raw_block_hashes':BLOCKS,'both_runs_byte_identical_all_four_blocks':True,'parities':res,'source_artifacts':{'S27C':17154072473,'S29':17155586836,'V108':16841313445,'J3600':16934648325},'L2_certified':False,'L3_certified':False,'RH_certified':False}
    out.write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
    print('S30 preflight PASS',flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('root',type=Path);a.add_argument('ancestors',type=Path);a.add_argument('out',type=Path);v=a.parse_args();main(v.root,v.ancestors,v.out)
