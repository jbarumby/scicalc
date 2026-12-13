"""Exact rational assessment of the 95 GL144 panels omitted analytically."""

import argparse
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from math import isqrt, prod
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
BETA_PATH = ROOT / 'NUMERIA_P93V129/evidence/beta-mpfr-crosscheck.json'
BETA_SHA = '6b3d0923571b9fd66031ce918b121e1adbf7fa426d139fd3f5fad145f2cf3adf'
SCHEDULE_SHA = '3e8b9fe980436e7e6be240c44f91d89cb0cdcbf8672ffcd0b98a94c475f06539'
FACTOR_SHA = 'b41e9bb20100581d139b8205abb033bb32545bc7cd29e5ac6df976aee6ff10ed'
SOURCE_COMMIT = 'f0be347e9bf33ce37e1e094308253d61df189557'
SOURCE_JOINT_SHA = '79305a3f26ce86e22ea7debce0942b078908d32819b4b0d6a875dd914bdc9ec4'
SOURCE_PREPARED_SHA = '1f29c3325414be649e88c8eec36b45cab442a7b1a3124b9163827d99af1e4f82'
BANDS = (0, 500, 1000, 2000, 3000, 4000, 4250, 4500)
OMITTED = (*range(93), 96, 97)
LOCALIZED = tuple(range(103, 109))
PRIMES = ((2, 2), (3, 3), (4, 2), (5, 5), (7, 7), (8, 2),
          (9, 3), (11, 11), (13, 13), (16, 2), (17, 17), (19, 19))
WIDTH = F(1567747107964574845403376415905098059221190157420217870999317688741496622992424149099200547, 10**90)
WIDTH_UPPER = F(196, 125)
ARCHIVED_R_CAP = 10**57
LEGACY_CAP = F(2, 10**29)
FIRST_DEGREE = 1200
AFTER_DEGREES = 1456
RICCATI_TERMS = 10
TAIL_BITS = 2048
ROOT_BITS = 768
R_LATTICE_BITS = 800
OLD_DIMENSION = 612


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def no_duplicates(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), 'duplicate JSON keys')
    return obj


def ceil_fraction(value):
    return -(-value.numerator // value.denominator)


def upward_sqrt(value, bits=ROOT_BITS):
    require(value >= 0, 'nonnegative square-root radicand required')
    scale = 1 << bits
    radicand = ceil_fraction(value * scale**2)
    root = isqrt(radicand)
    return F(root + (root**2 != radicand), scale)


def arctan_partial(x, terms):
    return sum((-1)**k * x**(2*k+1) / (2*k+1) for k in range(terms))


def pi_bounds():
    # Machin's identity, with alternating-series remainders.
    x, y = F(1, 5), F(1, 239)
    return (16 * arctan_partial(x, 4) - 4 * arctan_partial(y, 3),
            16 * arctan_partial(x, 5) - 4 * arctan_partial(y, 2))


def log_series(x, terms=24):
    require(1 <= x <= 2, 'reduced logarithm domain')
    z = (x - 1) / (x + 1)
    lower = 2 * sum(z**(2*k+1) / (2*k+1) for k in range(terms))
    return lower, lower + 2 * z**(2*terms+1) / ((2*terms+1) * (1-z*z))


def log_bounds(x):
    x = F(x)
    require(x >= 1, 'logarithm arguments must be at least one')
    k = x.numerator.bit_length() - x.denominator.bit_length()
    scale = 1 << k
    if x < scale:
        k -= 1
        scale >>= 1
    low, high = log_series(x / scale)
    l2, h2 = log_series(F(2))
    return low + k*l2, high + k*h2


def beta_caps(path=BETA_PATH):
    raw = Path(path).read_bytes()
    require(sha256(raw).hexdigest() == BETA_SHA, 'historical beta SHA-256 mismatch')
    record = json.loads(raw, object_pairs_hook=no_duplicates)
    rows = record['coefficients']
    require(record['schema'] == 'NUMERIA.P93V129.BETA_MPFR_CROSSCHECK.2'
            and record['source_commit'] == SOURCE_COMMIT
            and [row['j'] for row in rows] == list(range(len(BANDS)-1)),
            'historical coefficient context')
    beta = tuple(F(row['beta_exact_fraction']) for row in rows)
    require(all(0 < b < 1 for b in beta), 'beta outside the certified symbol range')
    return beta


def uniform_symbol_bounds(beta):
    """Prove the symbol bound from endpoint digamma and amplitude inequalities."""
    require(len(beta) == len(BANDS)-1 and all(0 < b < 1 for b in beta),
            'positive betas smaller than 1 required')
    pi_lower, pi_upper = pi_bounds()
    require(2 * WIDTH < 2 * WIDTH_UPPER < pi_lower < pi_upper, 'Fourier normalization bound')
    shift = 128
    x = F(1, 4) + shift
    y = F(BANDS[-1], 2)
    # At t=0 use all recurrence terms. At the upper endpoint their
    # real parts are positive, so they may be discarded for an upper bound.
    digamma_lower = log_bounds(x)[0] - 1/x - sum(1/(F(1, 4)+j) for j in range(shift))
    require(x*x + y*y < 2254**2, 'shifted digamma argument modulus')
    digamma_upper = log_bounds(2254)[1] + 1/x
    sqrt_scale = 128
    mass = sum(2*log_bounds(p)[1] / F(isqrt(q*sqrt_scale**2), sqrt_scale) for q, p in PRIMES)
    low = digamma_lower - log_bounds(pi_upper)[1] - 2 - mass
    high = digamma_upper - log_bounds(pi_lower)[0] - 2 + mass
    # Round to a short exact outward interval for serialization.
    low = F((low*1000).__floor__(), 1000)
    high = F(ceil_fraction(high*1000), 1000)
    require(-21 < low <= high < 21 and low-max(beta) > -22, 'regular symbol or beta cap')
    return low, high


def panel_schedule():
    cuts = sorted({*(F(i, 4) for i in range(65)), *range(16, 4500, 16), *BANDS})
    panels = tuple((l, r, next(j for j, (a, b) in enumerate(zip(BANDS, BANDS[1:])) if a <= l < r <= b))
                   for l, r in zip(cuts, cuts[1:]))
    canonical = json.dumps([[str(l), str(r), b] for l, r, b in panels], separators=(',', ':')).encode()
    require(len(panels) == 349 and sha256(canonical).hexdigest() == SCHEDULE_SHA,
            'historical panel schedule mismatch')
    return panels


def riccati_integral(degree, z):
    coefficients = [F(1, 2*degree+3)]
    for k in range(1, RICCATI_TERMS):
        numerator = sum(coefficients[i] * coefficients[k-1-i] for i in range(k))
        coefficients.append(numerator / (2*degree+2*k+3))
    return sum(c*z**(2*k+2)/(2*k+2) for k, c in enumerate(coefficients))


def squared_tails(cutoff):
    """Upper bounds for squared Q600 response norms, separate by parity."""
    require(type(cutoff) is int and 0 < cutoff <= 544, 'analytic omission cutoff')
    z = WIDTH_UPPER * cutoff
    z2 = z**2
    require(z2 < FIRST_DEGREE*(FIRST_DEGREE+1), 'positive increasing Bessel region')
    ln2_upper = F(693148, 10**6)
    require(log_series(F(2))[1] < ln2_upper, 'strict rational ln(2) upper bound')

    def ratio(n):
        return z2 / ((2*n+1)*(2*n+3))

    scale = 1 << TAIL_BITS
    raw = (2*FIRST_DEGREE+1) * (z**FIRST_DEGREE / prod(range(1, 2*FIRST_DEGREE+2, 2)))**2
    totals = [0, 0]
    for n in range(FIRST_DEGREE, AFTER_DEGREES):
        exponent = (2*riccati_integral(n, z) / ln2_upper).__floor__()
        # Ignoring the leading factor 2*a/pi (<1) is an upper bound.
        totals[n % 2] += ceil_fraction(raw * scale / (1 << exponent))
        raw *= ratio(n)
    for p in (0, 1):
        n = AFTER_DEGREES + p
        if p:
            raw *= ratio(n-1)
        q = ratio(n)*ratio(n+1)
        require(0 <= q < 1, 'decreasing two-step geometric ratio')
        totals[p] += ceil_fraction(raw * scale / (1-q))
    return tuple(F(u, scale) for u in totals)


def factor_norm_squares(path):
    """Authenticate and independently sum squares of exact factor entries."""
    with Path(path).open('rb') as stream:
        digest = sha256()
        for chunk in iter(lambda: stream.read(1 << 20), b''):
            digest.update(chunk)
        require(digest.hexdigest() == FACTOR_SHA, 'original R SHA-256 mismatch')
        stream.seek(0)
        with gzip.open(stream, mode='rt', encoding='utf-8') as factor:
            record = json.load(factor, object_pairs_hook=no_duplicates)
    rows = record['parities']
    require(record['schema'] == 'NUMERIA.P93V112.V108_REUSABLE_CONGRUENCE.1'
            and record['precision_bits'] == 768 and record['source_commit'] == SOURCE_COMMIT
            and record['source_joint_sha256'] == SOURCE_JOINT_SHA
            and record['source_prepared_sha256'] == SOURCE_PREPARED_SHA
            and [row['parity'] for row in rows] == [0, 1], 'original R provenance')
    squares = []
    for row in rows:
        entries = row['R_upper_triangular_exact_dyadic']
        require(row['dimension'] == OLD_DIMENSION and row['precision_bits'] == 768
                and len(entries) == OLD_DIMENSION*(OLD_DIMENSION+1)//2, 'original R triangular shape')
        total = 0
        for m, e in entries:
            require(type(m) is str and type(e) is int, 'original R dyadic encoding')
            integer = int(m)
            if integer:
                require(e >= -R_LATTICE_BITS, 'original R entry is below the certified lattice')
                total += (integer*integer) << (2*(e+R_LATTICE_BITS))
        square = F(total, 1 << (2*R_LATTICE_BITS))
        require(0 < square <= ARCHIVED_R_CAP**2, 'original R exceeds the inherited cap')
        squares.append(square)
    return tuple(squares)


def certify(*, beta_path=BETA_PATH, factor_path=None):
    panels = panel_schedule()
    low, high = uniform_symbol_bounds(beta_caps(beta_path))
    require(len(OMITTED) == len(set(OMITTED)) == 95 and not set(OMITTED).intersection(LOCALIZED)
            and len(set(range(len(panels))) - set(OMITTED) - set(LOCALIZED)) == 248,
            'analytic, localized and assembled panels must partition the rule')
    groups = (tuple(range(93)), (96,), (97,))
    require(tuple(i for group in groups for i in group) == OMITTED, 'incomplete omission coverage')
    norm_squares = None if factor_path is None else factor_norm_squares(factor_path)
    norm_caps = (F(ARCHIVED_R_CAP),)*2 if norm_squares is None else tuple(map(upward_sqrt, norm_squares))
    results = []
    totals = [F(0), F(0)]
    for group in groups:
        left, right = panels[group[0]][0], panels[group[-1]][1]
        length = sum(panels[i][1]-panels[i][0] for i in group)
        require(length == right-left and right.denominator == 1, 'group must cover a contiguous interval')
        tails = squared_tails(int(right))
        rows = []
        for p, (tail, r_cap) in enumerate(zip(tails, norm_caps, strict=True)):
            cross = 22*length*r_cap*upward_sqrt(tail)
            diagonal = 22*length*tail
            totals[p] += cross + diagonal
            rows.append({'parity': p, 'tail_squared_upper_exact': str(tail), 'cross_upper_exact': str(cross),
                         'diagonal_upper_exact': str(diagonal)})
        results.append({'panels': list(group), 'range': list(map(str, (left, right))), 'length_exact': str(length),
                        'parities': rows})
    require(all(u < LEGACY_CAP for u in totals), '95-panel omission bound reaches historical reserve')
    return {'schema': 'NUMERIA.P93V186F.ANALYTIC_OMISSIONS.1', 'historical_panel_schedule_sha256': SCHEDULE_SHA,
            'historical_beta_sha256': BETA_SHA, 'historical_factor_sha256': FACTOR_SHA,
            'original_factor_bytes_verified': norm_squares is not None, 'width_exact': str(WIDTH),
            'regular_symbol_outward_interval_exact': [str(low), str(high)], 'absolute_symbol_minus_beta_upper': 22,
            'factor_operator_norm_upper_exact': list(map(str, norm_caps)),
            'factor_frobenius_squared_replayed_exact': None if norm_squares is None else list(map(str, norm_squares)),
            'analytic_panel_count': len(OMITTED), 'localized_panels_outside_scope': list(LOCALIZED),
            'groups': results, 'joint_upper_exact_by_parity': list(map(str, totals)),
            'legacy_analytic_omission_cap_exact': str(LEGACY_CAP), 'bits_tail_lattice': TAIL_BITS,
            'bits_square_root_lattice': ROOT_BITS, 'riccati_terms': RICCATI_TERMS,
            'finite_degree_range': [FIRST_DEGREE, AFTER_DEGREES-1], 'joint_strictly_below_legacy_cap': True,
            'inherited_premises': ['same isometric historical A0 and V=(I-A0 A0*)F with Q600 V=V',
                                   'fixed historical width and GL144 quadrature on the certified panel schedule',
                                   *([] if norm_squares is not None else ['historical operator norm bound ||R|| <= 10^57'])],
            'retained_blocks': ['historical head'], 'affected_blocks': ['preconditioned cross', 'trailing diagonal'],
            'charge_rule': 'replace the prior 95-panel debit once in coordinates diag(R,I)',
            'candidate_operator_certified': False, 'crossing_certified': False, 'RH_certified': False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--beta', type=Path, default=BETA_PATH)
    parser.add_argument('--factor', type=Path, help='original authenticated R gzip artifact')
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    result = json.dumps(certify(beta_path=args.beta, factor_path=args.factor), indent=2, sort_keys=True)+'\n'
    if args.out is None:
        print(result, end='')
    else:
        args.out.write_text(result)


if __name__ == '__main__':
    main()
