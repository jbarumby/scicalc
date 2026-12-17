"""Re-verify a completed GitHub consolidation ZIP and every NMRD1 payload."""
from argparse import ArgumentParser
from pathlib import Path
from zipfile import ZipFile

from NUMERIA_V186S26.codec import unpack
from .aggregate_results import BLOCKS, SHAPES, digest, inputs, need, parse


def audit(path, expected_sha, output):
    need(digest(path.read_bytes())==expected_sha,'consolidated transport SHA-256')
    plan,_,prepared=inputs()
    expected_files={'RESULTS.json','normal.log','optimized.log'}|{f'p{p}-{k}.nmrd1.gz' for k,p in BLOCKS}
    with ZipFile(path) as archive:
        names=archive.namelist()
        need(len(names)==len(set(names)) and set(names)==expected_files|{'SHA256SUMS'},'consolidated ZIP membership')
        checked=set()
        for line in archive.read('SHA256SUMS').decode().splitlines():
            h,name=line.split('  ',1)
            need(name in expected_files and name not in checked and digest(archive.read(name))==h,'consolidated member SHA-256')
            checked.add(name)
        need(checked==expected_files,'manifest coverage')
        report=parse(archive.read('RESULTS.json'))
        need(report['artifact_receipts']==plan and report['prepared']['artifact']==prepared['id']
             and report['prepared']['sha256']==prepared['sha256'],'consolidated provenance mismatch')
        expected={i:a['id'] for a in plan for i in a['panels']}
        observations=report['panel_receipts']
        need(len(observations)==len(expected)==254 and {p['panel']:p['artifact'] for p in observations}==expected,
             'consolidated discrete panel coverage')
        need(report['missing_panels']==[] and report['full_discrete_coverage'] is True and
             report['panel_count']==254 and all(p['nodes']==144 for p in observations) and
             report['quadrature_nodes']==254*144 and report['matrix_intervals']==254*506000,'consolidated counts')
        need(all(report[key] is False for key in ('full_continuous_quadrature_certified','schur400_certified','schur250_certified',
                                                 'L2_certified','L3_certified','RH_certified')),'unwarranted flag')
        for k,p in BLOCKS:
            name=f'p{p}-{k}.nmrd1.gz'
            blob=archive.read(name)
            meta=report['matrix_sum_hashes'][name]
            need(digest(blob)==meta['sha256'] and len(blob)==meta['bytes'],'sum pins')
            n,m=SHAPES[k]
            rows=unpack(blob,n,m)
            if k=='D':
                need(all(rows[i][j]==rows[j][i] for i in range(n) for j in range(i)),'consolidated D symmetry')
        output.mkdir(parents=True,exist_ok=True)
        for name in ('RESULTS.json','normal.log','optimized.log','SHA256SUMS'):
            (output/name).write_bytes(archive.read(name))
    return report


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('zip',type=Path)
    parser.add_argument('--sha256',required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    result=audit(args.zip,args.sha256,args.out)
    print(f"Manifest and four matrices verified, {result['panel_count']} panels, {result['matrix_intervals']} intervals")
