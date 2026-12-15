"""Validate pinned raw B/D archive bytes and sum exact dyadic endpoints."""
import argparse,gzip,hashlib,io,json,os,re,subprocess,zipfile
from fractions import Fraction as F
from pathlib import Path
H=lambda b:hashlib.sha256(b).hexdigest()
BANDS=(0,500,1000,2000,3000,4000,4250,4500)
CUTS=sorted({*(F(i,4) for i in range(65)),*range(16,4500,16),*BANDS})
ANALYTIC=set(range(93))|{96,97}
TARGET=set(range(349))-ANALYTIC
PINS={'gram_sha256':'04ed6e3d3e7c5cc0d7b149da798657372130f13bf0ae9b2770ad03152e22e68a','source_nodes_sha256':'1733f156e8f2c684d1304e81fc59d3e852f02ccb6236603ae5059121504cdc9a','response_sha256':'ec6f16a2fe776173daa93d74bf4a0b6847877cbb9a758a66c719f7537a90bda3'}
RULE='492462a3d23b48aa0383b8cbdebe26de2a1eb482b15f738b81c8aaf18be18fd5'
RULE_FIELDS={'GL144_source_binding':True,'rule_document_sha256':RULE,'canonical_rows_sha256':'18d1e6b90541d7bc70e545a41b4bf30ca89392024df8d01983264319f18795c8','canonical_schedule_sha256':'3e8b9fe980436e7e6be240c44f91d89cb0cdcbf8672ffcd0b98a94c475f06539','moments_checked':288,'panel_count':349,'root_count':144,'fresh_arb_nodes_matched':144,'fresh_arb_weights_matched':144}
def need(x,m):
    if not x:raise ValueError(m)
def unique(pairs):
    d={}
    for k,v in pairs:need(k not in d,'duplicate JSON key');d[k]=v
    return d
def norm(a,e):
    if not a:return (0,0)
    z=(abs(a)&-abs(a)).bit_length()-1;return (a>>z,e+z)
def ep(p):
    need(type(p)==list and len(p)==2 and type(p[0])==str and len(p[0])<=300 and type(p[1])==int and abs(p[1])<=100000,'endpoint encoding');a=int(p[0]);need(str(a)==p[0],'canonical integer');return norm(a,p[1])
def add(a,b):
    x,e=a;y,f=b;t=min(e,f);return norm((x<<(e-t))+(y<<(f-t)),t)
def le(a,b):
    x,e=a;y,f=b;t=min(e,f);return x<<(e-t)<=y<<(f-t)
def pair(v):
    need(type(v)==list and len(v)==2,'interval');a,b=map(ep,v);need(le(a,b),'reversed interval');return a,b
def raw_json(b):return json.loads(b,object_pairs_hook=unique)
def load_betas(path):
    raw=path.read_bytes()
    need(H(raw)=='6b3d0923571b9fd66031ce918b121e1adbf7fa426d139fd3f5fad145f2cf3adf','beta registry SHA')
    c=raw_json(raw)['coefficients']
    need([r['j'] for r in c]==list(range(7)),'beta order')
    return [r['beta_exact_fraction'] for r in c]
def load_panel(z,p,betas):
    stem=f'panel-{p:03d}';raw=z.read(stem+'.json.gz');pin=z.read(stem+'.sha256').decode('ascii').strip();need(H(raw)==pin,'member SHA')
    with gzip.GzipFile(fileobj=io.BytesIO(raw)) as f:b=f.read((64<<20)+1)
    need(len(b)<=64<<20,'JSON size limit');d=raw_json(b);c=d['context'];a,h=CUTS[p:p+2];band=next(j for j in range(7) if BANDS[j]<=a<h<=BANDS[j+1])
    need(c['panel']==p and c['interval']==[str(a),str(h)] and c['node_indices']==list(range(144)) and c['beta_exact']==betas[band] and c['bits']==768 and c['backend']=='cylindrical' and c['rule_source_compatible'] is True and all(c[k]==v for k,v in PINS.items()),'panel context')
    need(c['factor_sha256'] is None and d['C']==[] and d['full_panel'] is True and d['archive_containment_verified'] is False,'raw-only flags');need(c.get('source_rule_sha256',RULE)==RULE,'rule context')
    matrices={}
    for name,n in [('B',612),('D',50)]:
        need(len(d[name])==2,'parities')
        for i,m in enumerate(d[name]):
            need(len(m)==n and all(len(r)==50 for r in m),'matrix shape');v=[pair(t) for r in m for t in r]
            if name=='D':
                for j in range(50):
                    for k in range(j):
                        x,y=v[j*50+k],v[k*50+j];need(le(x[0],y[1]) and le(y[0],x[1]),'opposite D disjoint')
            matrices[f'{i}_{name}']=v
    return matrices,pin
def sum_hash(v):
    h=hashlib.sha256()
    for (a,e),(b,f) in v:h.update(f'{a},{e};{b},{f}\n'.encode())
    return h.hexdigest()
def run(sources,root,out,betas,download=False,full=False):
    need(len(CUTS)==350 and len(TARGET)==254,'partition');ids=set();expected=set()
    for s in sources:
        need(s['id'] not in ids and re.fullmatch('[0-9a-f]{64}',s['sha256']),'artifact identity');ids.add(s['id']);ps=set(s['panels']);need(len(ps)==len(s['panels']) and ps<=TARGET and not ps&expected,'duplicate or non-target panel');expected|=ps
    if full:need(expected==TARGET,'full assembly missing panels')
    total={};receipts=[];out.mkdir(parents=True,exist_ok=True)
    for s in sorted(sources,key=lambda s:min(s['panels'])):
        path=root/s.get('filename',str(s['id'])+'.zip');temporary=False
        if not path.exists() and download:
            subprocess.run(['curl','--fail','--silent','--show-error','--location','--retry','2','--max-time','180','-H','Authorization: Bearer '+os.environ['GH_TOKEN'],'-H','Accept: application/vnd.github+json',f"https://api.github.com/repos/jbarumby/scicalc/actions/artifacts/{s['id']}/zip",'-o',str(path)],check=True);temporary=True
        need(path.stat().st_size==s.get('bytes',path.stat().st_size) and H(path.read_bytes())==s['sha256'],'transport SHA mismatch')
        with zipfile.ZipFile(path) as z:
            names=z.namelist();need(len(names)==len(set(names)),'duplicate ZIP members');actual={int(m.group(1)) for n in names if (m:=re.fullmatch(r'panel-(\d{3})\.json\.gz',n))};need(actual==set(s['panels']),'archive panel set mismatch')
            if 'GL144-binding.json' in names:rule=raw_json(z.read('GL144-binding.json'))
            else:
                measure=raw_json(z.read('measurements.json'));rule=measure['GL_rule_replay'];need(set(measure['panel_indices'])==actual,'measurements coverage')
            need(all(rule[k]==v for k,v in RULE_FIELDS.items()),'GL144 binding')
            for p in sorted(actual):
                m,pin=load_panel(z,p,betas)
                for k,v in m.items():total[k]=v if k not in total else [(add(x[0],y[0]),add(x[1],y[1])) for x,y in zip(total[k],v,strict=True)]
                receipts.append({'panel':p,'artifact_id':s['id'],'checkpoint_sha256':pin,'transport_sha256':s['sha256']});print('verified',p,flush=True)
        if temporary:path.unlink()
    need(set(x['panel'] for x in receipts)==expected,'coverage mismatch');hashes={k:sum_hash(v) for k,v in total.items()}
    record={'schema':'NUMERIA.V186S3.RAW_SUM.1','panels':sorted(expected),'missing_panels':sorted(TARGET-expected),'analytic_omissions':sorted(ANALYTIC),'sum_hashes':hashes,'archive_bytes_authenticated':True,'quadrature_recomputed':False,'raw_sum_complete':expected==TARGET,'historical_factor_identity':False,'historical_662_certified':False,'L2_certified':False,'L3_certified':False,'RH_certified':False}
    receipt={**record,'intervals_verified':len(expected)*66200,'D_transpose_pairs_verified':len(expected)*2450,'nodes_represented':len(expected)*144,'receipts':sorted(receipts,key=lambda r:r['panel'])}
    (out/'receipt.json').write_text(json.dumps(receipt,sort_keys=True,indent=2)+'\n')
    (out/'raw_sum.json.gz').write_bytes(gzip.compress(json.dumps({**record,'blocks':{k:[[[str(a),e],[str(b),f]] for (a,e),(b,f) in v] for k,v in total.items()}},sort_keys=True,separators=(',',':')).encode(),compresslevel=1,mtime=0))
    return receipt
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('catalog',type=Path);p.add_argument('zipdir',type=Path);p.add_argument('out',type=Path);p.add_argument('--beta-file',type=Path,required=True);p.add_argument('--download',action='store_true');p.add_argument('--full',action='store_true');a=p.parse_args();a.zipdir.mkdir(parents=True,exist_ok=True);run(raw_json(a.catalog.read_bytes())['sources'],a.zipdir,a.out,load_betas(a.beta_file),a.download,a.full)
