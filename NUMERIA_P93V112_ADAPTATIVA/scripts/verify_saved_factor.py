#!/usr/bin/env python3
"""Verify serialized V108 dyadic congruences without refactorization."""
import gzip
import json
from pathlib import Path
import os, sys

from flint import arb, ctx
V97_ROOT=Path(os.environ.get('NUMERIA_V97_ROOT','/tmp/scicalc-v97'))
sys.path.insert(0,str(V97_ROOT))
from NUMERIA_P93V40.precondition import verify_triangular_congruence
from NUMERIA_P93V95A.nodes import BITS
from NUMERIA_P93V97 import pilot as V97
from NUMERIA_P93V93B import joint as J

FINAL = Path(os.environ.get('NUMERIA_V97_FINAL','/tmp/NUMERIA_P93V97_final'))
CERT = Path(os.environ.get('NUMERIA_V112_FACTOR_OUT','/tmp/NUMERIA_P93V112_ADAPTATIVA/v108-reusable-congruence.json.gz'))

def dec(pair):
    return arb((int(pair[0]), int(pair[1])))

def main():
    certificate = json.loads(gzip.decompress(CERT.read_bytes()))
    if certificate['precision_bits'] != BITS or BITS != 768:
        raise ValueError('precision mismatch')
    joint = V97.load(FINAL / 'joint.json.gz')
    if joint['prepared_sha256'] != certificate['source_prepared_sha256']:
        raise ValueError('source head binding mismatch')
    with ctx.workprec(BITS):
        for p in (0, 1):
            source = J.unpack(joint['parities'][p]['head_lower_intervals'])
            row = certificate['parities'][p]
            n = row['dimension']
            pairs = row['R_upper_triangular_exact_dyadic']
            if len(pairs) != n*(n+1)//2:
                raise ValueError('factor shape mismatch')
            R = arb_mat_from_upper_pairs(pairs, n)
            if any(not R[i,j].is_exact() or (i>j and not R[i,j].is_zero())
                   for i in range(n) for j in range(n)):
                raise ValueError('factor not exact upper triangular')
            proof = verify_triangular_congruence(source, R, [n], 0)
            if not proof[0]['certified'] or proof[0]['row_margin_lower_dyadic'] != row['row_margin_lower_dyadic']:
                raise ArithmeticError(f'serialized factor proof mismatch, parity {p}: {proof}')
            print(json.dumps({'parity':p,'dimension':n,'precision_bits':BITS,
                              'certified':True,'row_margin_lower_dyadic':proof[0]['row_margin_lower_dyadic']},sort_keys=True),flush=True)

def arb_mat_from_upper_pairs(pairs,n):
    from flint import arb_mat
    values=[]; k=0
    for i in range(n):
        for j in range(n):
            if i<=j:
                values.append(dec(pairs[k])); k+=1
            else:
                values.append(arb(0))
    return arb_mat(n,n,values)

if __name__ == '__main__':
    main()
