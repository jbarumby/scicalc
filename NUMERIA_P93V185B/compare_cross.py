"""Optional validator of preconditioned C when the exact historical R is supplied."""

import argparse
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from flint import arb, arb_mat, ctx, fmpz_mat

from .recompute_increment import (
    ARCHIVE_SHA, BITS, GRAM_SHA, HI, INCREMENT_SHA, LO, PANELS, RANK, authentic, check,
    pair_bounds, parse, _ff,
)
from NUMERIA_P93V89.provenance import enclosure
from .chain import outward


FACTOR_SHA = 'b41e9bb20100581d139b8205abb033bb32545bc7cd29e5ac6df976aee6ff10ed'
OLD = LO+RANK
NEW = HI-LO
FACTOR_LATTICE_BITS = 800
Q = 1 << FACTOR_LATTICE_BITS
S = 1 << BITS


def factor_rows(path, diagnostic=False):
    raw = Path(path).read_bytes()
    digest = sha256(raw).hexdigest()
    check(diagnostic or digest == FACTOR_SHA, 'historical factor SHA mismatch')
    record = parse(gzip.decompress(raw))
    check(record['schema'] == 'NUMERIA.P93V112.V108_REUSABLE_CONGRUENCE.1'
          and record['precision_bits'] == BITS and record['source_commit'] == 'f0be347e9bf33ce37e1e094308253d61df189557'
          and record['source_joint_sha256'] == '79305a3f26ce86e22ea7debce0942b078908d32819b4b0d6a875dd914bdc9ec4'
          and record['source_prepared_sha256'] == '1f29c3325414be649e88c8eec36b45cab442a7b1a3124b9163827d99af1e4f82'
          and [r['parity'] for r in record['parities']] == [0,1], 'exact factor identity')
    return record['parities'], digest


def matrix(record):
    coeff = record['R_upper_triangular_exact_dyadic']
    check(record['dimension'] == OLD and record['precision_bits'] == BITS
          and len(coeff) == OLD*(OLD+1)//2, 'exact factor dimension')
    values = iter(coeff)
    result = arb_mat(OLD,OLD)
    for i in range(OLD):
        for j in range(i,OLD):
            a,e = next(values)
            x = arb((int(a),int(e)))
            check(x.is_finite() and x.is_exact(), 'exact dyadic R entry')
            result[i,j]=x
    return result


def scaled_integer(pair, bits, *, upper=False):
    mantissa, exponent = pair
    check(type(mantissa) is str and type(exponent) is int, 'dyadic endpoint encoding')
    m = int(mantissa)
    shift = exponent+bits
    if shift >= 0:
        return m << shift
    divisor = 1 << -shift
    return -((-m)//divisor) if upper else m//divisor


def exact_factor_on_lattice(sector):
    """Decode the triangular factor exactly on V142's Q=2^800 lattice."""
    n = sector["dimension"]
    pairs = sector["R_upper_triangular_exact_dyadic"]
    check(len(pairs) == n*(n+1)//2, 'triangular layout')
    values = []
    pos = 0
    for i in range(n):
        values.extend([0]*i)
        for _ in range(i, n):
            mantissa, exponent = pairs[pos]
            check(int(mantissa) == 0 or exponent >= -FACTOR_LATTICE_BITS,
                  'factor entry off historical lattice')
            values.append(scaled_integer((mantissa, exponent), FACTOR_LATTICE_BITS))
            pos += 1
    return fmpz_mat(n, n, values), fmpz_mat(n, n, list(map(abs, values)))


def integer_cross(sector, raw):
    """Signed center/error matrix products, with outward rounding once."""
    n, m = len(raw), len(raw[0])
    r, absolute_r = exact_factor_on_lattice(sector)
    check(r.nrows() == n and all(len(row) == m for row in raw), 'integer cross shape')
    centers, widths = [], []
    for row in raw:
        for lower, upper in row:
            a = scaled_integer(lower, BITS)
            b = scaled_integer(upper, BITS, upper=True)
            check(a <= b, 'integer cross endpoint order')
            centers.append(a+b)
            widths.append(b-a)
    center = r.transpose()*fmpz_mat(n, m, centers)
    error = absolute_r.transpose()*fmpz_mat(n, m, widths)
    return [[outward(int(center[i,j]-error[i,j]), int(center[i,j]+error[i,j]), 2*Q)
             for j in range(m)] for i in range(n)]


def summarize_cross(out, archived):
    width, archive_width = F(0), F(0)
    both, inside, reverse, disjoint = 0, 0, 0, []
    for i in range(OLD):
        for j in range(NEW):
            low, high = out(i,j)
            a,z = pair_bounds(archived[i][j])
            both += int(low<=z and a<=high)
            inside += int(a<=low and high<=z)
            reverse += int(low<=a and z<=high)
            width = max(width,high-low)
            archive_width = max(archive_width,z-a)
            if high<a or z<low:
                disjoint.append([i,j])
    return {'overlap_entries':both,'independent_inside_archive':inside,
            'archive_inside_independent':reverse,'independent_width_exact':str(width),
            'archived_width_exact':str(archive_width),'disjoint_indices':disjoint}


def candidate(path):
    authentic(path, ARCHIVE_SHA)
    with ZipFile(path) as bundle:
        raw = bundle.read('final/band1_partial-CD.json.gz')
    check(sha256(raw).hexdigest() == INCREMENT_SHA, 'increment SHA')
    record = parse(gzip.decompress(raw))
    check(record['source_R_sha256'] == FACTOR_SHA and record['panels'] == list(PANELS), 'increment factor identity')
    return [record['blocks'][f'{p}_C'] for p in (0,1)]


def compare(raw_path, factor_path, archived, diagnostic=False):
    rows, factor_digest = factor_rows(factor_path,diagnostic)
    raw_bytes = Path(raw_path).read_bytes()
    raw_hash = sha256(raw_bytes).hexdigest()
    raw = parse(gzip.decompress(raw_bytes))
    check(raw['schema'] == 'NUMERIA.P93V185B.INDEPENDENT_RAW_B_INCREMENT.1'
          and raw['source_gram_sha256'] == GRAM_SHA
          and raw['archived_increment_sha256'] == INCREMENT_SHA and raw['panel_indices'] == list(PANELS),
          'independently computed B context')
    records = []
    with ctx.workprec(BITS):
        for p, sector in enumerate(rows):
            check(len(raw['parities'][p]) == len(archived[p]) == OLD
                  and all(len(r) == NEW for r in raw['parities'][p]+archived[p]), 'cross shape')
            b = arb_mat([[enclosure(v) for v in row] for row in raw['parities'][p]])
            c = matrix(sector).transpose()*b
            bounds = integer_cross(sector, raw['parities'][p])
            arb_result = summarize_cross(lambda i,j: (_ff(c[i,j].lower()), _ff(c[i,j].upper())), archived[p])
            exact_result = summarize_cross(lambda i,j: (F(bounds[i][j][0], S), F(bounds[i][j][1], S)), archived[p])
            records.append({'parity':p, **arb_result, 'directed_integer_route':exact_result})
    return {'schema':'NUMERIA.P93V185B.INDEPENDENT_C_INCREMENT.1','factor_sha256':factor_digest,
            'historical_factor_sha256':FACTOR_SHA,'same_R_proven_by_sha256':factor_digest==FACTOR_SHA,
            'candidate_R_diagnostic_only':factor_digest!=FACTOR_SHA,
            'raw_B_sha256':raw_hash,'increment_member_sha256':INCREMENT_SHA, 'panel_indices':list(PANELS),
            'parities':records,'entire_increment_C_compatible':all(not r['disjoint_indices'] and not r['directed_integer_route']['disjoint_indices'] for r in records),
            'head650_release':False,'crossing_certified':False,'RH_certified':False}


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive',type=Path,required=True)
    p.add_argument('--raw-B',type=Path,required=True)
    p.add_argument('--factor',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--candidate-factor',action='store_true',
                   help='allow a different digest for a diagnostic comparison only')
    a = p.parse_args()
    a.out.write_text(json.dumps(compare(a.raw_B,a.factor,candidate(a.archive),a.candidate_factor),indent=2)+'\n')
