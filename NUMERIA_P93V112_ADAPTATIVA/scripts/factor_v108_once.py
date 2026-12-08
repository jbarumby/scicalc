#!/usr/bin/env python3
"""Generate and verify one reusable exact-dyadic congruence per V108 head."""
from hashlib import sha256
import json
from pathlib import Path
import gzip
import os
import sys

V97_ROOT = Path(os.environ.get('NUMERIA_V97_ROOT', '/tmp/scicalc-v97'))
sys.path.insert(0, str(V97_ROOT))

from flint import arb, arb_mat, ctx
from NUMERIA_P93V93B import joint as J
from NUMERIA_P93V40.precondition import _point_factor, verify_triangular_congruence
from NUMERIA_P93V40.interval_ldl import dyadic
from NUMERIA_P93V95A.nodes import BITS
from NUMERIA_P93V97 import pilot as V97

FINAL = Path(os.environ.get('NUMERIA_V97_FINAL', '/tmp/NUMERIA_P93V97_final'))
OUT = Path(os.environ.get('NUMERIA_V112_FACTOR_OUT', '/tmp/NUMERIA_P93V112_ADAPTATIVA/v108-reusable-congruence.json.gz'))

def file_sha(path):
    return sha256(Path(path).read_bytes()).hexdigest()

def encode_exact(x):
    if not x.is_exact():
        raise ValueError('factor entry is not exact')
    return dyadic(x)

def main():
    joint_path = FINAL / 'joint.json.gz'
    ordinary_path = FINAL / 'ordinary.json.gz'
    manifest_path = FINAL / 'SHA256SUMS'
    if not manifest_path.exists():
        raise FileNotFoundError(f'V97 final manifest missing: {manifest_path}')
    manifest = {}
    for line in manifest_path.read_text().splitlines():
        digest, name = line.split()
        manifest[name.removeprefix('./')] = digest
    actual = {p.name: file_sha(p) for p in FINAL.iterdir() if p.is_file() and p.name != 'SHA256SUMS'}
    if manifest != actual:
        raise ValueError('V97 final manifest mismatch')
    joint = V97.load(joint_path)
    if joint['schema'] != 'NUMERIA.P93V97.PILOT600.1' or not joint['pilot600_certified']:
        raise ValueError('V97 600 release record not certified')
    if joint['bits'] != BITS or BITS != 768 or len(joint['parities']) != 2:
        raise ValueError('unexpected dimensions, precision, or parity count')

    results = []
    with ctx.workprec(BITS):
        for p in (0, 1):
            saved = J.unpack(joint['parities'][p]['head_lower_intervals'])
            n = saved.nrows()
            if n != 612 or saved.ncols() != n:
                raise ValueError('V108 source head shape mismatch')
            lower, scaling, obstruction = _point_factor(saved, arb(0))
            if obstruction is not None or len(scaling) != n:
                raise ArithmeticError(f'point proposal obstructed at pivot {obstruction}')
            tri = arb_mat([[lower[i,j] for j in range(n)] for i in range(n)])
            inverse = tri.transpose().inv().mid()
            r = arb_mat(n, n, [
                (inverse[i,j] * scaling[j]).mid() if i <= j else arb(0)
                for i in range(n) for j in range(n)
            ])
            if not all(r[i,j].is_exact() and (i <= j or r[i,j].is_zero())
                       for i in range(n) for j in range(n)):
                raise ArithmeticError('proposal did not yield an exact upper-triangular dyadic factor')
            proof = verify_triangular_congruence(saved, r, [n], 0)
            if len(proof) != 1 or not proof[0]['certified']:
                raise ArithmeticError(f'fixed congruence did not certify parity {p}: {proof}')
            delta = arb(int(proof[0]['row_margin_lower_dyadic'][0])) * arb(2)**int(proof[0]['row_margin_lower_dyadic'][1])
            frob2 = sum((x*x for x in r.entries()), arb(0))
            abs_floor = (delta / frob2).lower()
            if not abs_floor > 0:
                raise ArithmeticError('positive absolute floor unavailable')
            results.append({
                'parity': p,
                'dimension': n,
                'precision_bits': BITS,
                'R_upper_triangular_exact_dyadic': [encode_exact(r[i,j]) for i in range(n) for j in range(i,n)],
                'factor_storage': 'flat row-major upper triangle i<=j; exact dyadic pairs; lower triangle is exactly zero',
                'row_margin_lower_dyadic': proof[0]['row_margin_lower_dyadic'],
                'absolute_eigenvalue_floor_lower_dyadic': dyadic(abs_floor),
                'factor_reused_from_v108': False,
                'factor_generated_once_for_future_low_rank_updates': True,
            })
            print(json.dumps({k:v for k,v in results[-1].items() if k != 'R_upper_triangular_exact_dyadic'}, sort_keys=True), flush=True)

    artifact = {
        'schema': 'NUMERIA.P93V112.V108_REUSABLE_CONGRUENCE.1',
        'source_run': 47713210317,
        'source_commit': 'f0be347e9bf33ce37e1e094308253d61df189557',
        'source_joint_sha256': file_sha(joint_path),
        'source_ordinary_sha256': file_sha(ordinary_path),
        'source_prepared_sha256': joint['prepared_sha256'],
        'gate_source_sha256': file_sha(V97_ROOT / 'NUMERIA_P93V40/precondition.py'),
        'precision_bits': BITS,
        'head_scope': 'archived 600+12 head_lower_intervals, already includes the unique V97 ordinary GL debit',
        'verification': 'R is exact dyadic upper triangular; Arb verifies strict diagonal dominance of R^T H R and a positive absolute floor',
        'quadrature_recomputed': False,
        'GL_debit_reapplied': False,
        'parities': results,
    }
    OUT.write_bytes(gzip.compress(json.dumps(artifact, separators=(',',':')).encode(), mtime=0))
    print('artifact', OUT, 'sha256', file_sha(OUT), flush=True)

if __name__ == '__main__':
    main()
