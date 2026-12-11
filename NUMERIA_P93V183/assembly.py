"""Directed audit of the fixed Qloc metric and missing edge corrections."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

from flint import arb, arb_mat, ctx

from .beta import historical_beta
from .schur import Blocks


ROOT = Path(__file__).resolve().parents[1]
RESPONSES = ROOT/'NUMERIA_P93V127/evidence/responses.json'
RESPONSES_SHA = 'ec6f16a2fe776173daa93d74bf4a0b6847877cbb9a758a66c719f7537a90bda3'
GEOMETRY_SHA = 'd06551f9852ace7d664244549e08bab5af972821559c7993282f4a7685234c03'
GRAM_SHA = '04ed6e3d3e7c5cc0d7b149da798657372130f13bf0ae9b2770ad03152e22e68a'
PREPARED_SHA = '4c2ee26a2e82351d3d849eb42c9dfad0dae14d64b5d448c37e1a4504f49da937'
PREPARED_LOSS_SHA = '791a137b5ed0dcefa7320e5d0de667c8e1caa98cee6d48a1d33b13609f74f3bd'
PREPARED_LOSS = Path(__file__).with_name('v97-prepared-loss.json')
HISTORICAL_SHA = {
    'NUMERIA_P93V97/pilot.py': '6050851d9eb4609ca0b31e3c33aa9066233bf2f6f4f890e938e57e4157dd5f27',
    'NUMERIA_P93V85/prime23.py': '2c4fc6f1b2798d7a6de669af7047fc7adf8da63fe6af1bd3a910dfdcfae33c7a',
    'NUMERIA_P93V93B/joint.py': 'b93d71c2bcc7a455679143c25da3816107fd59d64e8785b0485ce8221a1cb337',
    'NUMERIA_P93V87/moment_budget.json': 'db0f6410300552551ab35a4cc1ad5c9fc2942982571a49f8e43b5a7dd23f7e88',
}
WIDTH = F(1567747107964574845403376415905098059221190157420217870999317688741496622992424149099200547, 10**90)
RESERVE = (
    F(106211695345776840852608497784982288520981881351375101993, 54367919979753130426368000000000000000000000000000000000),
    F(106208693500815012914346526450905243199517342777156351993, 54367919979753130426368000000000000000000000000000000000),
)
BITS, NEW, RANK = 768, 50, 12
OMEGA, EDGE_NORM_SQUARED, R_CAP = 150_000_000, 48_000_000, 10**57
GAMMA_CAP = F(2005, 10**79)


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def dyadic(value):
    m, e = value.man_exp()
    return str(m), int(e)


def fraction(value):
    m, e = value.man_exp()
    return int(m)*F(2)**int(e)


def _interval(pair):
    require(len(pair) == 2 and all(type(x) is str and str(int(x)) == x for x in pair),
            'canonical fixed-lattice endpoints')
    lower, upper = map(int, pair)
    require(lower <= upper, 'ordered fixed-lattice endpoints')
    return arb((lower, -BITS)).union(arb((upper, -BITS)))


def metric(J):
    """Interval evaluation of G=I-JJ* and a lower bound using only the small Gram."""
    size, rank = J.nrows(), J.ncols()
    require(size >= rank > 0 and all(x.is_finite() for x in J.entries()), 'finite rectangular overlap matrix')
    jt = J.transpose()
    small = jt*J
    upper = max(sum((abs(small[i,j]).upper() for j in range(rank)), arb(0)).upper()
                for i in range(rank))
    floor = (1-upper).lower()
    require(floor > 0, 'positive complement metric not certified')
    gram = J*jt
    return arb_mat(size, size, [int(i==j)-gram[i,j] for i in range(size) for j in range(size)]), floor, upper


def metric_report(path=RESPONSES):
    """Confirm the published V126 enclosures and qualify their V182 linkage."""
    raw = Path(path).read_bytes()
    require(sha256(raw).hexdigest() == RESPONSES_SHA, 'V126 response bytes')
    data = json.loads(raw)
    require(data['schema'] == 'NUMERIA.P93V126.MOMENT_RESPONSES.1' and data['bits_fractional'] == BITS
            and data['source_hashes']['geometry'] == GEOMETRY_SHA
            and data['source_hashes']['prepared'] == PREPARED_SHA and data['gram_sha256'] == GRAM_SHA
            and [x['parity'] for x in data['geometry']] == [0, 1], 'V126 response geometry and provenance')
    rows = []
    with ctx.workprec(BITS):
        for p, source in enumerate(data['geometry']):
            entries = source['J_intervals_lattice']
            require(len(entries) == NEW and all(len(row) == RANK for row in entries), '50 by 12 V126 overlap')
            J = arb_mat([[_interval(x) for x in row] for row in entries])
            G, lower, upper = metric(J)
            require(lower > arb(24)/25, 'historical overlap fails the 24/25 metric lower bound')
            rows.append({'parity': p, 'dimension': G.nrows(), 'metric_lower_dyadic': dyadic(lower),
                         'J_norm_squared_upper_dyadic': dyadic(upper),
                         'metric_upper_exact': '1',
                         'certified_reserve_exact_if_same_operator': str(RESERVE[p])})
    return {'v126_response_sha256': RESPONSES_SHA, 'v116_geometry_sha256_from_v126': GEOMETRY_SHA,
            'v126_gram_sha256': GRAM_SHA, 'parities': rows,
            'metric_verified_on_published_V126_J': True, 'same_J_as_v182_verified': False}


def _log_unit(value):
    """Rational logarithm enclosure via the positive atanh series."""
    x = (value-1)/(value+1)
    lo = 2*sum(x**(2*k+1)/(2*k+1) for k in range(100))
    return lo, lo+2*x**201/(201*(1-x*x))


def _rational_gamma():
    ln2 = _log_unit(F(2))
    reduced = _log_unit(F(23, 16))
    lo, hi = (4*x+y for x, y in zip(ln2, reduced, strict=True))
    lower_delta, upper_delta = 2*WIDTH-hi, 2*WIDTH-lo
    square_root_lower = F(isqrt(23*10**40), 10**20)
    require(0 < lower_delta < upper_delta and 0 < square_root_lower**2 < 23, 'rational edge width')
    gamma = 4*hi/square_root_lower*(1+F(8, 15))*upper_delta
    require(gamma < GAMMA_CAP, 'rational edge coefficient cap')
    return gamma


def _historical_coefficients(floor):
    from NUMERIA_P93V85 import prime23
    from NUMERIA_P93V93B import joint

    source_root = Path(joint.__file__).resolve().parents[1]
    for filename, expected in HISTORICAL_SHA.items():
        require(sha256((source_root/filename).read_bytes()).hexdigest() == expected,
                f'historical source digest: {filename}')
    require(Path(prime23.__file__).resolve() == source_root/'NUMERIA_P93V85/prime23.py',
            'actual scalar module from the pinned historical tree')
    moment = json.loads((source_root/'NUMERIA_P93V87/moment_budget.json').read_text())
    selected = moment['trials'][-1]
    require(tuple(F(selected['parity_exterior_caps_exact'][x]) for x in ('even', 'odd')) == RESERVE,
            'historical parity reserves')
    with ctx.workprec(BITS):
        width = prime23.trial_width()
        require(width == WIDTH and prime23.OMEGA == OMEGA, 'unchanged V97 width and edge cutoff')
        _, gamma, epsilon = prime23.scalar_budget(width, prime23.prime_terms())
        outer = joint.budget(width, gamma, epsilon)
        require(outer['mu'] == floor and outer['outer']['edge_evaluation_norm_squared_upper'] == EDGE_NORM_SQUARED,
                'historical exterior floor and edge evaluation norm')
        actual = fraction(gamma)
        require(0 < actual < GAMMA_CAP and outer['edge'] == actual**2*EDGE_NORM_SQUARED*1024/floor,
                'historical directed edge coefficient and outer Schur correction')
        return {'gamma_exact': str(actual), 'outer_edge_exact': str(outer['edge']),
                'scalar_edge_epsilon_upper_dyadic': dyadic(epsilon), 'source_sha256': HISTORICAL_SHA}


def edge_report(*, replay_source=False):
    """Bound the new edge cross/tail, preserving the edge in the old head."""
    floor = F(historical_beta()['common_tail_floor_exact'])
    require(floor > 0 and _rational_gamma() < GAMMA_CAP, 'positive V97 exterior floor and rational gamma cap')
    with ctx.workprec(128):
        require(arb(OMEGA)/arb.pi() < EDGE_NORM_SQUARED, 'directed edge evaluation norm')
    outer_edge = GAMMA_CAP**2*EDGE_NORM_SQUARED*1024/floor
    # The preserved old block already contains its edge. The new cross is
    # rank one, and the new trailing debit is negative semidefinite.
    joint = (GAMMA_CAP+outer_edge)*EDGE_NORM_SQUARED*(R_CAP+1)
    require(joint < F(1, 10**11), 'edge cross plus trailing debit exceeds cap')
    return {'gamma_upper_exact': str(GAMMA_CAP), 'outer_edge_upper_exact': str(outer_edge),
            'edge_norm_squared_upper': EDGE_NORM_SQUARED, 'R_norm_required_upper': str(R_CAP),
            'conditional_cross_and_tail_norm_upper_exact': str(joint),
            'conditional_cross_and_tail_upper_decimal_cap': '1e-11',
            'historical_v97_edge_coefficient_source_replayed': replay_source,
            'historical_v97_source': _historical_coefficients(floor) if replay_source else None,
            'actual_v120_R_cap_independently_replayed': False,
            'location_geometry_assumption': 'orthonormal old basis and new V=(I-P_loc)F, ||V||<=1',
            'old_head_edge_debit_remains_in_place': True}


def append_scalar_terms(fixed_head, discrete_cross, discrete_trailing, j, parity, loss_upper):
    """Extend a fixed V97 head using V97 scalar conventions and preconditioned C.

    The caller admits both the head and the scalar upper bound. The returned
    matrix has still to pay the missing edge, omitted nodes and relevant beta
    difference. The second return value is only the new physical Gram block.
    """
    require(type(parity) is int and parity in (0, 1), 'parity')
    loss = F(loss_upper)
    require(loss >= 0, 'nonnegative exact scalar upper bound')
    with ctx.workprec(BITS):
        gram, _, _ = metric(j)
        require(fixed_head.nrows() == fixed_head.ncols() == discrete_cross.nrows()
                and discrete_cross.ncols() == gram.nrows() == discrete_trailing.nrows() == discrete_trailing.ncols(),
                'assembled block shapes')
        scalar = 2-RESERVE[parity]-loss
        diagonal = discrete_trailing+(arb(scalar.numerator)/scalar.denominator)*gram
    return Blocks(fixed_head, discrete_cross, diagonal), gram


def historical_scalar_report(geometry):
    """Bind the recorded V97 losses to the historical scalar convention."""
    raw = PREPARED_LOSS.read_bytes()
    require(sha256(raw).hexdigest() == PREPARED_LOSS_SHA, 'V97 extracted scalar digest')
    record = json.loads(raw)
    require(record['archive_sha256'] == PREPARED_SHA and F(record['width_exact']) == WIDTH
            and record['archive_member_sha256']['refined-gram.json'] == GRAM_SHA
            and (record['legendre_modes_per_parity'], record['moment_directions_per_parity'],
                 record['bits'], record['nodes_per_exceptional_block']) == (600, 12, 768, 128)
            and [row['parity'] for row in record['parities']] == [0, 1],
            'V97 historical loss source context')
    rows = []
    for parity, entry in enumerate(record['parities']):
        mantissa, exponent = entry['loss_before_ordinary_upper_dyadic']
        loss = int(mantissa)*F(2)**exponent
        metric_m, metric_e = geometry['parities'][parity]['metric_lower_dyadic']
        metric_lower = int(metric_m)*F(2)**metric_e
        coefficient = 2-RESERVE[parity]-loss
        require(0 < loss and coefficient > 0, 'positive fixed-geometry scalar coefficient')
        rows.append({'parity': parity, 'historical_fixed_head_loss_exact': str(loss),
                     'scalar_coefficient_if_same_operator_exact': str(coefficient),
                     'scalar_block_floor_if_same_operator_exact': str(coefficient*metric_lower)})
    return {'extracted_loss_sha256': PREPARED_LOSS_SHA, 'sectors': rows,
            'head_loss_already_embedded': True, 'v182_scalar_binding_verified': False}


def audit_nonquadrature(*, replay_source=False):
    geometry = metric_report()
    return {'schema': 'NUMERIA.P93V183.NONQUADRATURE.1',
            'metric': geometry, 'edge': edge_report(replay_source=replay_source),
            'historical_scalar': historical_scalar_report(geometry),
            'localized_ordinary_and_exceptional_new_blocks_zero_by_geometry': True,
            'fixed_P600_pole_approximation_new_blocks_zero_by_geometry': True,
            'old_scalar_budget_preserved_and_new_scalar_on_G_required': True,
            'v97_prepared_nonordinary_scalar_values_authenticated': True,
            'candidate_comparison_performed': False, 'head650_release': False,
            'crossing_certified': False, 'RH_certified': False}


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--historical-v97', action='store_true')
    args = p.parse_args()
    print(json.dumps(audit_nonquadrature(replay_source=args.historical_v97), indent=2))
