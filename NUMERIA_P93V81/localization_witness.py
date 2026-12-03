"""Directed lower witness for the uncompressed V80 deficit multiplier norm."""

import argparse
import json
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx

from .localization import CellMeanKernel, _arb, _inputs, _require


BLOCK = 60
CELL_OFFSET = (605, 623)
THRESHOLD = Fraction(17, 10)
BITS = 192


def run(table, certificate):
    """Use a cell-constant vector in the Fourier Gram for each parity."""
    width, left, bounds, masses, input_identity = _inputs(table, certificate)
    start, stop = (int(i) for i in bounds[BLOCK:BLOCK+2])
    _require((start, stop) == CELL_OFFSET, "V80 witness block geometry")
    cells = left[start:stop].tolist()
    mass = masses[start:stop]
    result = {}
    with ctx.workprec(BITS):
        kernel = CellMeanKernel(width)
        for parity, sign in (('even', 1), ('odd', -1)):
            # In a cell-constant orthonormal basis of L2(dnu), the Gram
            # entries are sqrt(m_i m_j) Kbar_ij. Choose v_i=sqrt(m_i).
            numerator = sum((_arb(mass[i]*mass[j])*kernel.signed(t, u, sign)
                             for i, t in enumerate(cells) for j, u in enumerate(cells)), arb(0))
            bound = (numerator/_arb(sum(mass))).lower()
            _require(bound > _arb(THRESHOLD), "directed lower witness exceeds 17/10")
            m, e = bound.man_exp()
            result[parity] = {'rayleigh_lower_dyadic': [int(m), int(e)]}

    return {'schema': 'NUMERIA.P93V81.UNCOMPRESSED_DEFICIT_LOWER.1',
            'table_sha256': input_identity['table_sha256'],
            'spectral_certificate_sha256': input_identity['spectral_certificate_sha256'],
            'width_exact': str(width), 'block_index': BLOCK, 'csv_cell_offsets': [start, stop],
            'left_cell_endpoints_units_1_over_16': cells, 'precision_bits': BITS,
            'excluded_uncompressed_cap_exact': str(THRESHOLD), 'parities': result,
            'scope': 'Norm of the positive V80 deficit multiplier on each full parity space '
                     'before compression to the complement of the first 600 modes.',
            'crossing_certified': False}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('table', type=Path)
    parser.add_argument('certificate', type=Path)
    parser.add_argument('--verify', metavar='REPORT', type=Path)
    args = parser.parse_args()
    result = run(args.table, args.certificate)
    if args.verify:
        _require(result == json.loads(args.verify.read_text(encoding='ascii')),
                 'archived lower witness differs from directed replay')
        print(f'Verified {args.verify}')
    else:
        print(json.dumps(result, indent=2))
