"""Convert one pinned N675/N750 raw panel to enclosing NMRD1 endpoints."""
from argparse import ArgumentParser
from fractions import Fraction
import gzip
import json
from pathlib import Path
from zipfile import ZipFile

from NUMERIA_V186S26.codec import BITS, pack, unpack
from .aggregate_results import GEO, GRAM, NODES, RULE, beta_values, digest, inputs, need, parse, schedule

FORMATS={675:('NUMERIA.V186S17.RAW_PANEL675.1',662,25,'previous'),750:('NUMERIA.V186S21.RAW_PANEL750.1',687,75,'latest')}


def bound(endpoint,upper):
    need(isinstance(endpoint,list) and len(endpoint)==2 and type(endpoint[0]) is str and type(endpoint[1]) is int,'old dyadic endpoint')
    mantissa,exp=int(endpoint[0]),endpoint[1]+BITS
    if exp>=0:
        return mantissa<<exp
    denominator=1<<(-exp)
    return -((-mantissa)//denominator) if upper else mantissa//denominator


def convert(path,index,N,output):
    schema,head,tail,key=FORMATS[N]
    _,linked,_=inputs()
    aid,pin=linked[key][index]
    need(digest(path.read_bytes())==pin,'legacy ZIP SHA-256')
    stem=f'panel-{index:03d}-{N}'
    with ZipFile(path) as archive:
        names=archive.namelist()
        need(len(names)==len(set(names)),'duplicate ZIP member')
        raw=archive.read(stem+'.json.gz')
        member_pin=digest(raw)
        need(archive.read(stem+'.sha256')==f'{member_pin}\n'.encode(),'legacy member SHA-256')
    record=parse(gzip.decompress(raw))
    left,right,band=schedule()[index]
    expected={'schema':schema,'N':N,'panel':index,'bits':BITS,'old_dimension':head,'new_dimension':tail,'band':band,
              'interval':[left,right],'nodes':list(range(144)),'geometry_member_sha256':GEO,
              'gram_sha256':GRAM,'source_nodes_sha256':NODES,'factor_sha256':None}
    need(all(record.get(k)==v for k,v in expected.items()) and Fraction(record['beta_exact'])==beta_values()[band],'legacy context or beta')
    need(record['rule']['rule_document_sha256']==RULE and record['rule']['GL144_source_binding'] is True,
         'legacy rule binding')
    need(record['operator_certified'] is False and record['full_panel'] is True,'legacy flags')
    prior=linked['sources'][index]
    need((record['old_artifact_id'],record['old_transport_sha256'])==prior,'legacy parent raw block identity')
    if N==750:
        need((record['previous_artifact_id'],record['previous_transport_sha256'])==linked['previous'][index],
             'legacy N675 parent identity')
    output.mkdir(parents=True,exist_ok=True)
    blocks=[]
    for key,n in [('B',head),('D',tail)]:
        need(len(record[key])==2,'legacy matrix parities')
        for p,rows in enumerate(record[key]):
            nr=[[(bound(lo,False),bound(hi,True)) for lo,hi in row] for row in rows]
            result=pack(nr,n,tail)
            need(unpack(result,n,tail)==nr,'NMRD1 roundtrip')
            name=f'{stem}-p{p}-{key}.nmrd1.gz'
            (output/name).write_bytes(result)
            blocks.append({'name':name,'sha256':digest(result),'bytes':len(result),'shape':[n,tail]})
    receipt={'artifact':aid,'archive_sha256':pin,'member_sha256':member_pin,'panel':index,'N':N,
             'interval_count':2*(head*tail+tail*tail),'blocks':blocks,'raw_quadrature_only':True}
    (output/'CONVERSION.json').write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    return receipt


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    parser.add_argument('--panel',type=int,required=True)
    parser.add_argument('--N',type=int,choices=FORMATS,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    print(json.dumps(convert(args.archive,args.panel,args.N,args.out),sort_keys=True))
