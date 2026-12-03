"""Signed localization for the authenticated V80 eleven-term deficit table."""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction
from functools import lru_cache
from math import isqrt, lcm
from pathlib import Path

import numpy as np
from flint import arb, ctx
from scipy.linalg import eigvalsh

from NUMERIA_P93V70.block_cert import FIX, interval, ldlt
from NUMERIA_P93V79_POST_CLOSURE.next_nineteen import feasibility
from NUMERIA_P93V80.localize import dyadic
from NUMERIA_P93V80.propose import P, START, STOP
from NUMERIA_P93V80.replay import rows


CELL = Fraction(1, 16)
MASS_SCALE = 2**20
KERNEL_SCALE = 2**20
CROSS_SCALE = 2**28
PHASE_SCALE = 2**36
LUT_SCALE = 1024
PI_LO = Fraction(333, 106)
FACTOR_GRID = (2, 3, 4, 5, 6, 8, 10, 12, 14, 16, 20, 24, 32)


def _require(condition, explanation):
    if not condition:
        raise ArithmeticError(explanation)


def _ceil(value):
    return -(-value.numerator // value.denominator)


def _arb(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def _endpoint(value):
    mantissa, exponent = value.man_exp()
    return int(mantissa) * Fraction(2)**int(exponent)


def _lattice(value):
    return interval(_endpoint(value.lower()), _endpoint(value.upper()))


class CellMeanKernel:
    """Exact cell-mean signed sinc via a second primitive and Arb enclosures."""

    def __init__(self, half_width):
        self.width = Fraction(half_width)
        self.a = _arb(self.width)
        self.pi = arb.pi()
        self.primitive = lru_cache(maxsize=65536)(self._primitive)
        self.mean = lru_cache(maxsize=65536)(self._mean)

    def _primitive(self, units):
        t = arb(units) / 16
        z = self.a*t
        return (t*z.si() + z.cos()/self.a)/self.pi

    def _mean(self, units):
        return 256*(self.primitive(abs(units + 1)) - 2*self.primitive(units)
                    + self.primitive(abs(units - 1)))

    def signed(self, left, right, parity):
        _require(parity in (-1, 1), "unknown parity")
        return self.mean(abs(left-right)) + parity*self.mean(left+right+1)


def certify_local_block(left, masses, parity, kernel):
    """Upper-bound the weighted Fourier block without sampling the operator."""
    _require(len(left) == len(masses) and len(left) > 0 and min(masses) > 0,
             "local block geometry")
    entries = [[kernel.signed(i, j, parity) for j in left] for i in left]
    middle = np.array([[float(x.mid()) for x in row] for row in entries])
    scale = np.sqrt(np.array(masses, dtype=float))
    n = len(masses)
    lower_fidelity = eigvalsh(middle*scale[:, None]*scale[None, :],
                              subset_by_index=[n-1, n-1])[0]
    variance = _variance(masses, kernel)
    proposals = Fraction(int(np.ceil(lower_fidelity*10**7)) + 1, 10**7)
    for padding in (Fraction(0), Fraction(1, 10**6), Fraction(1, 10**4)):
        candidate = proposals + padding
        try:
            pivot = _local_pivot(entries, masses, candidate)
        except ArithmeticError:
            continue
        return candidate + variance, pivot
    raise ArithmeticError("directed interval LDL did not certify a local block")


def _variance(masses, kernel):
    # Cell Poincare and parity Plancherel bound the orthogonal-to-means part.
    return max(masses)*CELL*kernel.width**2/PI_LO**2


def _local_pivot(entries, masses, mean_cap):
    _require(mean_cap > 0, "positive local mean cap")
    n = len(entries)
    matrix = [[_lattice(-entries[i][j] + (_arb(mean_cap/masses[i]) if i == j else 0))
               for j in range(n)] for i in range(n)]
    return Fraction(ldlt(matrix), FIX)


class PhaseUpper:
    """Integer bounds of the unnormalized |sin(a x)/x| between cells."""

    def __init__(self, width, max_cell_endpoint):
        # For interval [d,d+2]/16 the center is (2d+2)/32.  Reduce its
        # phase modulo any nearest integer multiple of pi, adding all errors.
        scaled_a = width * PHASE_SCALE/32
        self.a = scaled_a.numerator // scaled_a.denominator
        self.a_error = _ceil(scaled_a) - self.a
        pi = arb.pi()*PHASE_SCALE
        pi_lower = _endpoint(pi.lower())
        self.p = pi_lower.numerator // pi_lower.denominator
        self.p_error = _ceil(_endpoint(pi.upper())) - self.p
        _require(PI_LO < _endpoint(arb.pi().lower()) and 0 < width < Fraction(3, 2),
                 "width and pi premises")
        _require((4*max_cell_endpoint+2)*(self.a+self.a_error) + 4*self.p < 2**62,
                 "phase reduction must fit int64")
        lookup = []
        for j in range(2049):
            x = Fraction(j, LUT_SCALE)
            bound = min(Fraction(1), x - x**3/6 + x**5/120) if x <= Fraction(3, 2) else 1
            lookup.append(_ceil(KERNEL_SCALE*bound))
        self.lookup = np.array(lookup, dtype=np.int64)

    def __call__(self, left):
        _require(left.min() > 0, "off-diagonal phase distance must be positive")
        center = 2*left + 2
        phase = center*self.a
        multiple = (phase + self.p//2)//self.p
        radius = center*self.a_error + multiple*self.p_error + 2*(self.a+self.a_error)
        reduced = np.abs(phase-multiple*self.p) + radius
        step = PHASE_SCALE//LUT_SCALE
        index = np.minimum(2048, (reduced+step-1)//step)
        return (16*self.lookup[index] + left-1)//left


def cross_bounds(left, bounds, masses, width):
    """Hilbert--Schmidt caps for base-mass off-diagonal blocks in 2^-28/pi."""
    _require(len(left) == len(masses) and len(left) and bounds[0] == 0
             and bounds[-1] == len(left) and left[0] > 0 and np.all(np.diff(left) > 0)
             and np.all(np.diff(bounds) > 0), "cross block geometry")
    mass_units = np.array([_ceil(x*MASS_SCALE) for x in masses], dtype=np.int64)
    max_mass = int(mass_units.max())
    phase = PhaseUpper(width, int(left[-1])+1)
    max_block = int(np.diff(bounds).max())
    count = len(bounds)-1
    matrix = np.zeros((count, count), dtype=np.int64)
    for i, (start, stop) in enumerate(zip(bounds[:-1], bounds[1:], strict=True)):
        if i+1 == count:
            break
        here, there = left[start:stop, None], left[None, stop:]
        kernel = phase(there-here-1) + phase(here+there)
        biggest = int(kernel.max())
        _require(biggest**2*max_mass < 2**63 and max_mass < 2**38,
                 "directed cross products must fit int64")
        first = kernel**2*mass_units[start:stop, None]
        hi, lo = first >> 24, first & (2**24-1)
        _require((_ceil(Fraction(biggest**2*max_mass**2, 2**24))+1)*max_block**2 < 2**63,
                 "directed cross sums must fit int64")
        paired = hi*mass_units[None, stop:] + ((lo*mass_units[None, stop:] + 2**24-1) >> 24)
        totals = np.add.reduceat(paired.sum(axis=0), bounds[i+1:-1]-stop)
        upper = [isqrt(int(value)-1)+1 if value else 0 for value in totals]
        matrix[i, i+1:] = upper
        matrix[i+1:, i] = upper
    return matrix


def exact_schur(matrix, diagonals, factors, weights):
    """Replay the diagonally scaled weighted Schur rows in exact rationals."""
    n = len(diagonals)
    _require(matrix.shape == (n, n) and n == len(factors) == len(weights)
             and min(factors) > 1 and min(weights) > 0 and np.all(matrix >= 0),
             "invalid Schur data")
    denominator = lcm(*(factor-1 for factor in factors))
    weighted = np.array([w*k*(denominator//(k-1)) for w, k in zip(weights, factors, strict=True)], dtype=object)
    cap = Fraction(0)
    worst = 0
    for start in range(0, n, 64):
        sums = matrix[start:start+64].astype(object)@weighted
        for j, numerator in enumerate(sums, start):
            row = diagonals[j]*Fraction(factors[j], factors[j]-1)
            row += Fraction(int(numerator), CROSS_SCALE*weights[j]*denominator)/PI_LO
            if row > cap:
                cap, worst = row, j
    return cap, worst


def _propose_weights(cross, diagonals, factors, iterations=140):
    alpha = np.array([k/(k-1) for k in factors])
    diag = np.array(diagonals, dtype=float)*alpha
    weights = np.ones(len(factors))
    for _ in range(iterations):
        weights = cross@(alpha*weights) + diag*weights
        weights /= weights.max()
    return np.maximum(1, np.rint(weights*2**48)).astype(np.int64).tolist()


def _adaptive_factors(diagonals, target):
    return [next((k for k in FACTOR_GRID if base*Fraction(k, k-1) < target), FACTOR_GRID[-1])
            for base in diagonals]


def _verify_spectral(table, certificate):
    table_sha = hashlib.sha256(table.read_bytes()).hexdigest()
    spectral_bytes = certificate.read_bytes()
    cert = json.loads(spectral_bytes)
    _require(cert['schema'] == 'NUMERIA.P93V80.ELEVEN_TERM_REPLAY.1'
             and cert['status'] == 'certified' and cert['table_sha256'] == table_sha
             and cert['start'] == START and cert['stop'] == STOP
             and cert['prime_powers'] == [q for q, _ in P], "certified spectral input")
    margins = ('minimum_omitted_lower_dyadic', 'minimum_listed_lower_dyadic', 'tail_margin_lower_dyadic')
    _require(all(dyadic(cert[key]) > 0 for key in margins), "spectral margins")
    return table_sha, hashlib.sha256(spectral_bytes).hexdigest()


def _inputs(table, certificate):
    table, certificate = Path(table), Path(certificate)
    table_sha, certificate_sha = _verify_spectral(table, certificate)
    width = Fraction(feasibility()['trial_half_width_exact'])
    cells = list(rows(table))
    _require(cells and hashlib.sha256(table.read_bytes()).hexdigest() == table_sha,
             "deficit table changed or is empty")
    left, right, deficits = np.array(cells, dtype=np.int64).T
    bounds = np.r_[0, np.flatnonzero(left[1:]-right[:-1] > 32)+1, len(cells)]
    masses = [Fraction(int(d), 16_000_000) for d in deficits]
    identity = {'schema': 'NUMERIA.P93V81.SIGNED_LOCALIZATION.1', 'table_sha256': table_sha,
                'spectral_certificate_sha256': certificate_sha, 'width_exact': str(width),
                'cell_count': len(cells), 'block_cell_offsets': bounds.tolist()}
    return width, left, bounds, masses, identity


def _factor_options(diags):
    largest = [max(a, b) for a, b in zip(diags['even'], diags['odd'], strict=True)]
    options = {'uniform_32': [32]*len(largest)}
    for hundredths in (175, 180, 185, 190):
        options[f'adaptive_{hundredths}'] = _adaptive_factors(largest, Fraction(hundredths, 100))
    return options


def run(table, certificate):
    """Propose signed block caps and rigorously compare Young charges."""
    width, left, bounds, masses, identity = _inputs(table, certificate)
    diags, pivots = {}, {}
    with ctx.workprec(192):
        kernel = CellMeanKernel(width)
        for key, parity in (("even", 1), ("odd", -1)):
            results = [certify_local_block(left[start:stop].tolist(), masses[start:stop], parity, kernel)
                       for start, stop in zip(bounds[:-1], bounds[1:], strict=True)]
            diags[key], pivots[key] = zip(*results, strict=True)
        matrix = cross_bounds(left, bounds, masses, width)
    float_cross = matrix.astype(float)/(CROSS_SCALE*float(PI_LO))
    trials = {}
    for name, factors in _factor_options(diags).items():
        per_parity = {}
        for key in diags:
            weights = _propose_weights(float_cross, diags[key], factors)
            cap, worst = exact_schur(matrix, diags[key], factors, weights)
            per_parity[key] = {'c_exact': str(cap), 'worst_block': worst, 'weights': weights}
        cap = max(Fraction(r['c_exact']) for r in per_parity.values())
        trials[name] = {'c_exact': str(cap), 'positive_reserve': cap < 2-Fraction(1, 10**30),
                        'parities': per_parity, 'young_factors_by_block': factors}
    return {**identity, 'trials': trials,
            'local_caps_by_parity': {p: [str(v) for v in caps] for p, caps in diags.items()},
            'minimum_interval_pivot_by_parity': {p: str(min(v)) for p, v in pivots.items()},
            'crossing_certified': False}


def verify(table, certificate, report):
    """Replay archived caps and weights with Arb and integers, returning the report."""
    if isinstance(report, (str, Path)):
        archive = Path(report)
        if archive.suffix == '.gz':
            with gzip.open(archive, 'rt', encoding='ascii') as source:
                report = json.load(source)
        else:
            report = json.loads(archive.read_text(encoding='ascii'))
    width, left, bounds, masses, identity = _inputs(table, certificate)
    _require(all(report.get(key) == value for key, value in identity.items())
             and report['crossing_certified'] is False, "signed localization identity")
    parities = {'even': 1, 'odd': -1}
    _require(report['local_caps_by_parity'].keys() == parities.keys()
             and report['minimum_interval_pivot_by_parity'].keys() == parities.keys(),
             "required signed parities")
    diags = {key: list(map(Fraction, report['local_caps_by_parity'][key])) for key in parities}
    with ctx.workprec(192):
        kernel = CellMeanKernel(width)
        for key, parity in parities.items():
            _require(len(diags[key]) == len(bounds)-1, "local cap block count")
            pivots = []
            for cap, start, stop in zip(diags[key], bounds[:-1], bounds[1:], strict=True):
                block_left, block_masses = left[start:stop].tolist(), masses[start:stop]
                entries = [[kernel.signed(i, j, parity) for j in block_left] for i in block_left]
                pivots.append(_local_pivot(entries, block_masses, cap-_variance(block_masses, kernel)))
            _require(min(pivots) == Fraction(report['minimum_interval_pivot_by_parity'][key]),
                     "archived minimum pivot differs from directed replay")
        matrix = cross_bounds(left, bounds, masses, width)
    options = _factor_options(diags)
    _require({'uniform_32', 'adaptive_175'} <= report['trials'].keys() <= options.keys(),
             "required Young trials")
    for name, trial in report['trials'].items():
        factors = trial['young_factors_by_block']
        _require(factors == options[name] and all(type(k) is int for k in factors)
                 and trial['parities'].keys() == parities.keys(), "archived Young scheme")
        bounds_by_parity = []
        for key in parities:
            row = trial['parities'][key]
            weights = row['weights']
            _require(all(type(w) is int and 0 < w <= 2**48 for w in weights), "archived weights")
            cap, worst = exact_schur(matrix, diags[key], factors, weights)
            _require(cap == Fraction(row['c_exact']) and worst == row['worst_block'],
                     "archived parity cap differs from directed replay")
            bounds_by_parity.append(cap)
        cap = max(bounds_by_parity)
        _require(cap == Fraction(trial['c_exact'])
                 and trial['positive_reserve'] is (cap < 2-Fraction(1, 10**30)),
                 "archived common cap differs from directed replay")
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('table', type=Path)
    parser.add_argument('certificate', type=Path)
    parser.add_argument('--verify', metavar='REPORT', type=Path)
    args = parser.parse_args()
    if args.verify:
        verified = verify(args.table, args.certificate, args.verify)
        print(json.dumps({name: trial['c_exact'] for name, trial in verified['trials'].items()}))
    else:
        print(json.dumps(run(args.table, args.certificate), indent=2))
