"""Strictly authenticate V93B and recertify archived 36-dimensional heads."""
import hashlib,json
from pathlib import Path
from fractions import Fraction as F
from zipfile import ZipFile
from flint import arb_mat,ctx
from NUMERIA_P93V89.provenance import enclosure
from NUMERIA_P93V89.basis import decode
from NUMERIA_P93V40.precondition import certify_by_congruence
from NUMERIA_P93V85.prime23 import check
SHA='d945d21a9e4389ff0b05b58241e84e5ce4502e3f6163590abed8e41381526a98'
MEMBERS={'components.json','joint-schur.json','ordinary-signed.json','SHA256SUMS','refined-gram.json','replay.log'}
def audit(path,out):
    path=Path(path)
    check(hashlib.sha256(path.read_bytes()).hexdigest()==SHA,'pinned V93B archive')
    with ZipFile(path) as z:
        check(len(z.namelist())==len(MEMBERS) and set(z.namelist())==MEMBERS,'exact ZIP membership')
        data={n:z.read(n) for n in MEMBERS}
    manifest={}
    for row in data['SHA256SUMS'].decode('ascii').splitlines():
        h,n=row.split();n=n.removeprefix('./')
        check(n not in manifest,'duplicate manifest entry');manifest[n]=h
    check(manifest=={n:hashlib.sha256(v).hexdigest() for n,v in data.items() if n!='SHA256SUMS'},'complete V93B manifest')
    head=json.loads(data['joint-schur.json']);ordinary=json.loads(data['ordinary-signed.json'])
    gram=json.loads(data['refined-gram.json']);comp=json.loads(data['components.json'])
    check(head['schema']=='NUMERIA.P93V93B.DIRECTIONAL_JOINT.1' and head['modes']==24 and head['moment_rank']==12
          and head['bits']==768 and head['all_small_prefixes_certified'] is True
          and head['ordinary_sha256']==manifest['ordinary-signed.json'] and head['components_sha256']==manifest['components.json']
          and ordinary['all_cells']==36990 and ordinary['modes']==24 and gram['nodes_per_block']==64
          and F(head['width_exact'])==F(gram['width_exact'])==F(comp['width_exact'])
          and [p['parity'] for p in head['parities']]==[0,1],'V93B source context')
    floors=[]
    with ctx.workprec(768):
        for p in head['parities']:
            check(all(r['certified'] for r in p['prefixes']),'historical prefix results')
            H=arb_mat([[enclosure(x) for x in row] for row in p['head_lower_intervals']])
            ids=list(range(24,36))+list(range(24))
            h=arb_mat(36,36,[H[i,j] for i in ids for j in ids])
            proof=certify_by_congruence(h,[36],F(0),absolute_bound=True)
            check(proof['status']=='certified','archived joint interval replay')
            floor=decode(proof['prefixes'][-1]['absolute_margin_lower_dyadic'])
            check(floor>0,'archived positive floor')
            floors.append({'parity':p['parity'],'proof':proof})
            print('archived 24+12 recertified',p['parity'],float(floor),flush=True)
    (Path(out)/'handoff.json').write_text(json.dumps({'schema':'NUMERIA.P93V94.V93B_HANDOFF.1','zip_sha256':SHA,
             'manifest':manifest,'floors':floors,'crossing_certified':False},indent=2)+'\n')
    return gram,ordinary,head
