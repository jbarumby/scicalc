"""Reconcile disjoint authenticated stage receipts and merge NMRD1 sums exactly."""
from argparse import ArgumentParser
from pathlib import Path

from NUMERIA_V186S26.codec import unpack
from .aggregate_results import BLOCKS, SHAPES, digest, inputs, need, parse, sum_into, write_sum


def merge(shard_paths, output):
    plan,_,prep=inputs()
    expected={a['id']:a for a in plan}
    authenticated,receipts,totals={},[],{}
    for path in shard_paths:
        report=parse((path/'RESULTS.json').read_bytes())
        need(report['schema']=='NUMERIA.V186S27C.RAW_SUM.1' and report['prepared']['artifact']==prep['id']
             and report['prepared']['sha256']==prep['sha256'],'wrong shard source')
        ids=set()
        for a in report['artifact_receipts']:
            aid=a['id']
            need(aid in expected and a==expected[aid] and aid not in authenticated,'wrong or duplicate artifact receipt')
            ids.add(aid)
            authenticated[aid]=a
        seen=set()
        for rec in report['panel_receipts']:
            aid,i=rec['artifact'],rec['panel']
            need(aid in ids and i in expected[aid]['panels'] and i not in seen and rec['nodes']==144,'wrong or duplicate panel receipt')
            seen.add(i)
        need(seen=={i for aid in ids for i in expected[aid]['panels']} and seen,'shard does not cover its pinned artifacts')
        for k,p in BLOCKS:
            name=f'p{p}-{k}.nmrd1.gz'
            meta=report['matrix_sum_hashes'][name]
            data=(path/name).read_bytes()
            need(meta['sha256']==digest(data) and meta['bytes']==len(data) and meta['shape']==list(SHAPES[k]),'shard matrix payload')
            sum_into(totals,(k,p),unpack(data,*SHAPES[k]))
        receipts.extend(report['panel_receipts'])
    need(authenticated==expected,'cannot certify incomplete discrete coverage')
    return write_sum(output,totals,receipts,[authenticated[a['id']] for a in plan],report['prepared'])


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('shards',type=Path,nargs='+')
    args=parser.parse_args()
    result=merge(args.shards,args.out)
    print(f"{result['panel_count']} verified panels, {result['matrix_intervals']} intervals")
