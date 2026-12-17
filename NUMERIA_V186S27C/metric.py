"""Authenticate J3600 and test the actual 400-dimensional projected metric."""
from argparse import ArgumentParser
from pathlib import Path
import json
from zipfile import ZipFile

from flint import arb, ctx

from NUMERIA_V186S26.codec import BITS, pack, unpack
from .aggregate_results import GEO, GRAM, NODES, digest, need, parse
from .schur import dyadic_string, eye, matrix, positivity, sub, symmetric

GEO_ZIP = '86c2424511cb0d462dee7273ed85760255643db13aad1985132ec19009a4806a'


def lattice(x,upper):
    m,e=x.man_exp()
    m,e=int(m),int(e)+BITS
    if e>=0:
        return m<<e
    scale=1<<(-e)
    return -(-m//scale) if upper else m//scale


def run_metrics(path,output):
    need(digest(path.read_bytes())==GEO_ZIP,'J3600 transport SHA-256')
    with ZipFile(path) as archive:
        need(archive.namelist()==['J3600.json'],'geometry membership')
        raw=archive.read('J3600.json')
    need(digest(raw)==GEO,'J3600 member SHA-256')
    data=parse(raw)
    need(data['schema']=='NUMERIA.V186S15.J3600.1' and data['N']==3600 and data['dimension']==3000
         and data['rank']==12 and data['gram_sha256']==GRAM and data['source_nodes_sha256']==NODES and
         data['operator_certified'] is False and len(data['J'])==2,'pinned J geometry')
    output.mkdir(parents=True,exist_ok=True)
    result=[]
    with ctx.workprec(BITS):
        for p,rows in enumerate(data['J']):
            need(len(rows)==3000 and all(len(r)==12 for r in rows),'geometry size')
            J=matrix(rows[:400],400,12)
            endpoints=[[(lattice(J[i,j].lower(),False),lattice(J[i,j].upper(),True)) for j in range(12)] for i in range(400)]
            name=f'J400-p{p}.nmrd1.gz'
            body=pack(endpoints,400,12)
            # Certify the metric over the exported enclosure, including outward rounding.
            decoded=unpack(body,400,12)
            need(decoded==endpoints,'J400 NMRD1 roundtrip')
            for i,row in enumerate(decoded):
                for j,(lo,hi) in enumerate(row):
                    J[i,j]=arb((lo,-BITS)).union(arb((hi,-BITS)))
            small=symmetric(eye(12)-J.transpose()*J)
            metric=positivity(small)
            upper,lower=sub(J,0,150,0,12),sub(J,150,400,0,12)
            offdiag=upper*lower.transpose()
            norm_upper=sum((abs(x).abs_upper()*abs(x).abs_upper() for x in offdiag.entries()),arb(0)).sqrt().upper()
            (output/name).write_bytes(body)
            result.append({'parity':p,'metric_400_positive':metric['positive'],'method_of_rank12_test':metric,
                           'metric_floor_dyadic':metric.get('spectral_floor_dyadic'),'cross_frobenius_upper_dyadic':dyadic_string(norm_upper),
                           'J400_file':name,'J400_sha256':digest(body)})
    report={'geometry_zip_sha256':GEO_ZIP,'geometry_member_sha256':GEO,'dimension':400,'results':result,
            'schur400_certified':False,'L2_certified':False,'L3_certified':False,'RH_certified':False}
    (output/'METRIC.json').write_text(json.dumps(report,sort_keys=True,indent=2)+'\n')


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('geometry',type=Path)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    run_metrics(args.geometry,args.out)
