"""Serializable outward dyadic checkpoints before the Schur factorization."""
from gzip import compress,decompress
from hashlib import sha256
import json
from pathlib import Path

from flint import arb,arb_mat
from NUMERIA_V186S41.angular import enclosure


def pack(path,config,matrices,meta):
    doc={"config":config,"assembly":meta,"symmetric_matrices":{
        key:[enclosure(M[i,j]) for i in range(M.nrows()) for j in range(i,M.ncols())]
        for key,M in matrices.items()}}
    encoded=json.dumps(doc,sort_keys=True,separators=(",",":")).encode()
    payload=compress(encoded,compresslevel=3,mtime=0)
    pin=sha256(payload).hexdigest()
    for file,data in ((path,payload),(Path(str(path)+".sha256"),(pin+"\n").encode())):
        temp=file.with_suffix(file.suffix+".partial")
        temp.write_bytes(data)
        temp.replace(file)
    return pin


def unpack(path,config,names,expected_pin=None):
    payload=path.read_bytes()
    pin=sha256(payload).hexdigest()
    if (Path(str(path)+".sha256").read_text().strip()!=pin
            or expected_pin is not None and expected_pin!=pin):
        raise ArithmeticError("checkpoint SHA-256 mismatch")
    doc=json.loads(decompress(payload))
    arrays=doc["symmetric_matrices"]
    if doc["config"]!=config or set(arrays)!=set(names):
        raise ArithmeticError("checkpoint model or inventory mismatch")
    n=config["head_modes_max"]
    matrices={}
    for key,values in arrays.items():
        if len(values)!=n*(n+1)//2:
            raise ArithmeticError("checkpoint dimension mismatch")
        M=arb_mat(n,n)
        it=iter(values)
        for i in range(n):
            for j in range(i,n):
                record=next(it)
                lo,hi=(arb((int(record[k][0]),int(record[k][1]))) for k in ("lo","hi"))
                if not (lo.is_finite() and hi.is_finite() and lo<=hi):
                    raise ArithmeticError("invalid directed interval")
                M[i,j]=M[j,i]=lo.union(hi)
        matrices[key]=M
    return matrices,doc["assembly"],pin
