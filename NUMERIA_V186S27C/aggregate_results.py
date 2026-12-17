"""Authenticate and sum historical S25/S26 quadrature panels on the NMRD1 lattice."""
from argparse import ArgumentParser
from fractions import Fraction
import gzip
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import re
import subprocess
from zipfile import ZipFile

from NUMERIA_V186S26.codec import BITS, pack, unpack

ROOT = Path(__file__).resolve().parents[1]
HERE = Path(__file__).resolve().parent
CATALOG_SHA = '8933833bbc9dfef28dae3ba34f23ae9201e2854fe5944b24ebd9970129abf20b'
INVENTORY_SHA = '732489f3f378431c4b6ef78a09097075cbf17d8cd3ecfdbbf49511ec45a21ca4'
BETA_SHA = '6b3d0923571b9fd66031ce918b121e1adbf7fa426d139fd3f5fad145f2cf3adf'
GEO = '38cf8e9e007a13427b3d0f8173b15a000ee8f0817d8df4225a097889f4691c82'
GRAM = '04ed6e3d3e7c5cc0d7b149da798657372130f13bf0ae9b2770ad03152e22e68a'
NODES = '1733f156e8f2c684d1304e81fc59d3e852f02ccb6236603ae5059121504cdc9a'
RULE = '492462a3d23b48aa0383b8cbdebe26de2a1eb482b15f738b81c8aaf18be18fd5'
RULE_ROWS = '18d1e6b90541d7bc70e545a41b4bf30ca89392024df8d01983264319f18795c8'
RULE_SCHEDULE = '3e8b9fe980436e7e6be240c44f91d89cb0cdcbf8672ffcd0b98a94c475f06539'
PILOT_SOURCE = '51cc6cd8e08670f9f946cd3eff7a79dfad921ea7e55c2cb98e25248c693116cd'
PILOTS = {110:16949316322,145:16949981770,220:16948068155,348:16949066586}
PILOT_PARENTS = {
    110: (16937723362,'2671aed2c81dcde36852b78e272571cad7986550bd665488ea9d2b05e27e8af6',16941959708,'539b888e9edff3a096e9637490bb3366b26511466d0d742b03078066f6eacae3'),
    145: (16938318963,'7afb08bb55bb4ffa5ca1cf9fccddb74939c64651599661dc1b0d75cd7ec4a5a8',16944645269,'2fd57b20d68daca2abed7ac36c0d90d984037c198de7cec4503eac760944aa3c'),
    220: (16938318970,'097b32b2140f0fc87476ea4db695c345678bf57d8de0f9257637cd4047340b42',16941714584,'59b36adb8c1de1fc5565770778c524eac4d263738e9b738df9d7ab59d553ac03'),
    348: (16938408578,'abaa0032e30208840846e1e1a6b14d0a03dbf92a1de0caac450b6a0dd2b5bc70',16944450085,'d5b95eb9613cbb9fb0446dd51245864e61903848b106d303719b3feae3515eb4'),
}
EDGES = (0,500,1000,2000,3000,4000,4250,4500)
OMITTED = frozenset((*range(93),96,97))
SHAPES = {'B':(762,250),'D':(250,250)}
BLOCKS = tuple((kind,p) for kind in SHAPES for p in (0,1))


def need(value, message):
    if not value:
        raise ArithmeticError(message)


def digest(raw):
    return sha256(raw).hexdigest()


def unique(items):
    out=dict(items)
    need(len(out)==len(items),'duplicate JSON key')
    return out


def parse(raw):
    return json.loads(raw,object_pairs_hook=unique)


def authenticate(path, pin):
    raw=path.read_bytes()
    need(digest(raw)==pin,f'SHA-256 mismatch for {path.name}')
    return parse(raw)


def decode_dyadic(pair):
    """A single exact tuple is the python-flint mantissa/exponent constructor."""
    from flint import arb
    need(isinstance(pair,list) and len(pair)==2 and all(type(x) in (str,int) for x in pair),'dyadic pair')
    value=arb(tuple(map(int,pair)))
    need(value.is_finite() and value.is_exact(),'exact dyadic')
    return value


def decode_three_dyadics(lower,upper,floor):
    """Decode both enclosure endpoints and a signed shifted floor identically."""
    lo,hi,h=map(decode_dyadic,(lower,upper,floor))
    need(lo<=hi,'ordered dyadic enclosure')
    return lo.union(hi),h


def schedule():
    cuts=sorted({*(Fraction(i,4) for i in range(65)),*range(16,4500,16),*EDGES})
    values=[(str(left),str(right),next(i for i,(a,b) in enumerate(zip(EDGES,EDGES[1:])) if a<=left<right<=b))
            for left,right in zip(cuts,cuts[1:])]
    need(len(values)==349 and digest(json.dumps(values,separators=(',',':')).encode())==RULE_SCHEDULE,
         'exact GL144 schedule')
    return values


def coverage_plan(inventory,catalog):
    stages=inventory['stages']
    panel_total=set(range(len(schedule())))
    active=panel_total-OMITTED
    linked={}
    for key,stage in [('sources',None),('previous','S20'),('latest','S24')]:
        table={}
        remote={a['id']:a for a in stages[stage]['artifacts']} if stage else {}
        for source in catalog[key]:
            if stage:
                entry=remote[source['id']]
                need((entry['sha256'],entry['bytes'])==(source['sha256'],source['bytes']),'old stage transport binding')
            for i in source['panels']:
                need(i not in table,'duplicate source panel')
                table[i]=(source['id'],source['sha256'])
        need(set(table)==(active-set(PILOTS) if stage else active),'source panel coverage')
        linked[key]=table
    for i,(p,ps,l,ls) in PILOT_PARENTS.items():
        linked['previous'][i]=(p,ps)
        linked['latest'][i]=(l,ls)
    need(set(catalog['remaining'])==active-set(PILOTS) and len(catalog['remaining'])==250,'remaining partition')
    need(set(catalog['excluded_completed_pilots'])==PILOTS.keys(),'pilot list')
    jobs={}
    for job in stages['S26']['jobs']:
        if job['name']=='prepare':
            need(job['conclusion']=='success','prepare job')
            continue
        match=re.fullmatch(r'evaluate \((batch-[0-9]{2}), ([0-9,]+)\)',job['name'])
        need(match and job['conclusion']=='success','evaluate job')
        name,panels=match.groups()
        need(name not in jobs,'duplicate job')
        jobs[name]=list(map(int,panels.split(',')))
    by_name={a['name']:a for a in stages['S26']['artifacts']}
    by_id={a['id']:a for a in stages['S25-pilots']['artifacts']}
    batches=[]
    done=set()
    for group in catalog['groups']:
        name,indices=group['id'],group['panels']
        need(name in jobs and jobs[name]==indices and len(set(indices))==len(indices)==10,'batch mapping')
        need(not done.intersection(indices),'duplicate scheduled panel')
        done.update(indices)
        batches.append({**by_name[f'v186s26-{name}-attempt-1'],'panels':indices,'run':stages['S26']['run']})
    need(len(batches)==25 and len(jobs)==25 and done==active-set(PILOTS),'incomplete batch jobs')
    for i,aid in PILOTS.items():
        a=by_id[aid]
        need(a['name']==f'v186s25-panel-{i}-attempt-1' and i not in done,'pilot identity')
        batches.append({**a,'panels':[i],'run':stages['S25-pilots']['run']})
        done.add(i)
    need(done==active,'partition does not cover 254')
    return batches,linked


def beta_values():
    beta=authenticate(HERE/'pinned'/'beta.json',BETA_SHA)
    need([r['j'] for r in beta['coefficients']]==list(range(7)),'beta order')
    return [Fraction(r['beta_exact_fraction']) for r in beta['coefficients']]


def open_zip(entry,cache,github):
    path=cache/f"{entry['id']}.zip"
    if path.is_file():
        raw=path.read_bytes()
    else:
        need(github,f'payload absent for artifact {entry["id"]}')
        command=['gh','api',f'repos/jbarumby/scicalc/actions/artifacts/{entry["id"]}/zip']
        downloaded=subprocess.run(command,capture_output=True,timeout=600)
        need(downloaded.returncode==0,f'GitHub payload unavailable for artifact {entry["id"]}')
        raw=downloaded.stdout
    need(len(raw)==entry['bytes'] and digest(raw)==entry['sha256'],f'transport digest {entry["id"]}')
    return ZipFile(BytesIO(raw))


def sum_into(totals,key,values):
    if key not in totals:
        totals[key]=values
        return
    for a,b in zip(totals[key],values,strict=True):
        for j,(lo,hi) in enumerate(b):
            x,y=a[j]
            a[j]=(lo+x,hi+y)


def panel_context(d,index,sched,beta,linked):
    lo,hi,band=sched[index]
    verified={'schema':'NUMERIA.V186S25.RAW_PANEL1000.1','N':1000,'old_dimension':762,'new_dimension':250,
              'bits':BITS,'panel':index,'interval':[lo,hi],'band':band,'nodes':list(range(144)),
              'geometry_member_sha256':GEO,'gram_sha256':GRAM,'source_nodes_sha256':NODES,
              'pilot_member_sha256':PILOT_SOURCE if index in PILOTS else None,'factor_sha256':None,
              'blocked_product_intersections':809600,'nodal_prefix_intersections':14400,'old_prefix_intersections':66200,
              'previous_prefix_intersections':34350,'latest_prefix_intersections':114300,'cylindrical_spot_nodes':4,
              'encoding':'NMRD1 fixed 768-bit lattice'}
    need(all(d.get(k)==v for k,v in verified.items()) and Fraction(d['beta_exact'])==beta[band],'panel context or beta')
    need(d['full_panel'] is True and all(d[key] is False for key in ('full_quadrature','operator_certified','RH_certified')),
         'panel flags')
    rule={'rule_document_sha256':RULE,'canonical_rows_sha256':RULE_ROWS,'canonical_schedule_sha256':RULE_SCHEDULE,
          'moments_checked':288,'root_count':144,'panel_count':349}
    need(d['rule']['GL144_source_binding'] is True and all(d['rule'].get(k)==v for k,v in rule.items()),'GL144 source')
    for param,source in [('old','sources'),('previous','previous'),('latest','latest')]:
        aid,pin=linked[source][index]
        need((d[param+'_artifact_id'],d[param+'_transport_sha256'])==(aid,pin)
             and re.fullmatch('[0-9a-f]{64}',d[param+'_member_sha256']),'prior-panel source link')


def consume(entry,cache,github,totals,linked,betas,sched):
    receipts=[]
    expected=set()
    with open_zip(entry,cache,github) as archive:
        actual=archive.namelist()
        need(len(actual)==len(set(actual)),'duplicate ZIP member')
        for i in entry['panels']:
            stem=f'panel-{i:03d}-1000'
            names=[stem+'.json.gz',stem+'.sha256']+[f'{stem}-p{p}-{k}.bin.gz' for k,p in BLOCKS]
            expected.update(names)
        need(set(actual)==expected,'ZIP member coverage')
        for i in entry['panels']:
            stem=f'panel-{i:03d}-1000'
            blob=archive.read(stem+'.json.gz')
            record_sha=digest(blob)
            need(archive.read(stem+'.sha256')==f'{record_sha}\n'.encode(),'record member SHA-256')
            rec=parse(gzip.decompress(blob))
            panel_context(rec,i,sched,betas,linked)
            payload={}
            for k,p in BLOCKS:
                need(len(rec[k])==2,'two parity payloads')
                meta=rec[k][p]
                n,m=SHAPES[k]
                name=f'{stem}-p{p}-{k}.bin.gz'
                need(meta['name']==name and meta['shape']==[n,m],'matrix payload identity')
                body=archive.read(name)
                need(len(body)==meta['bytes'] and digest(body)==meta['sha256'],'matrix payload SHA-256')
                rows=unpack(body,n,m)
                if k=='D':
                    need(all(rows[x][y]==rows[y][x] for x in range(n) for y in range(x)),'diagonal block lost symmetry')
                sum_into(totals,(k,p),rows)
                payload[f'p{p}-{k}']=meta['sha256']
            receipts.append({'panel':i,'record_sha256':record_sha,'matrix_sha256':payload,'artifact':entry['id'],'nodes':144})
    return receipts


def prepared_metadata(entry,cache,github):
    with open_zip(entry,cache,github) as archive:
        need(sorted(archive.namelist())==['nodes.json','refined-gram.json'],'prepared ZIP membership')
        need(digest(archive.read('nodes.json'))==NODES and digest(archive.read('refined-gram.json'))==GRAM,'prepared member SHA-256')
    return {'artifact':entry['id'],'sha256':entry['sha256'],'nodes_sha256':NODES,'gram_sha256':GRAM}


def write_sum(output,totals,receipts,entries,prepared):
    output.mkdir(parents=True,exist_ok=True)
    covered={r['panel'] for r in receipts}
    need(len(covered)==len(receipts),'duplicate summed panel')
    hashes={}
    for k,p in BLOCKS:
        if (k,p) not in totals:
            continue
        name=f'p{p}-{k}.nmrd1.gz'
        data=pack(totals[(k,p)],*SHAPES[k])
        (output/name).write_bytes(data)
        hashes[name]={'sha256':digest(data),'bytes':len(data),'shape':list(SHAPES[k])}
    expected=set(range(len(schedule())))-OMITTED
    need(covered<=expected,'unexpected covered panel')
    result={'schema':'NUMERIA.V186S27C.RAW_SUM.1','source':'historical S25/S26 raw discrete GL144 blocks',
            'panel_receipts':sorted(receipts,key=lambda r:r['panel']),'artifact_receipts':entries,'prepared':prepared,
            'matrix_sum_hashes':hashes,'panel_count':len(covered),'expected_discrete_panels':len(expected),
            'matrix_intervals':sum(n*m for n,m in SHAPES.values())*2*len(covered),
            'quadrature_nodes':sum(r['nodes'] for r in receipts),'missing_panels':sorted(expected-covered),
            'analytically_omitted_panels':sorted(OMITTED),'full_discrete_coverage':covered==expected,
            'full_continuous_quadrature_certified':False,'schur400_certified':False,'schur250_certified':False,
            'L2_certified':False,'L3_certified':False,'RH_certified':False}
    (output/'RESULTS.json').write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    return result


def inputs():
    catalog=authenticate(ROOT/'NUMERIA_V186S26'/'source_catalog.json',CATALOG_SHA)
    inv=authenticate(HERE/'ci_inventory.json',INVENTORY_SHA)
    plan,linked=coverage_plan(inv,catalog)
    prepared=[a for a in inv['stages']['S26']['artifacts'] if a['name']=='v186s26-prepared']
    need(len(prepared)==1,'prepared artifact ID')
    return plan,linked,prepared[0]


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--cache',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--github',action='store_true')
    parser.add_argument('--require-full',action='store_true')
    parser.add_argument('--ids',nargs='+',type=int)
    args=parser.parse_args()
    plan,linked,prepared_source=inputs()
    available=[a for a in plan if (args.ids is None or a['id'] in args.ids) and
               (args.github or (args.cache/f"{a['id']}.zip").is_file())]
    need(args.ids is None or set(args.ids)=={a['id'] for a in available},'selected artifact missing')
    if args.require_full:
        need(len(available)==len(plan),'incomplete full replay inputs')
    prepared=prepared_metadata(prepared_source,args.cache,args.github)
    totals,receipts={},[]
    betas,sched=beta_values(),schedule()
    for entry in available:
        receipts.extend(consume(entry,args.cache,args.github,totals,linked,betas,sched))
        print(f"artifact {entry['id']} SHA-256 verified, {len(receipts)} panels summed",flush=True)
    result=write_sum(args.out,totals,receipts,available,prepared)
    print(f"{result['panel_count']}/{result['expected_discrete_panels']} authenticated discrete panels")


if __name__=='__main__':
    main()
