"""Directed ordinary-table debit in the V88 Q600 orthonormal directions."""

import argparse
import csv
from fractions import Fraction as F
from hashlib import sha256
import io
import json
from math import factorial
from pathlib import Path

from flint import arb, arb_mat, ctx

from NUMERIA_P93V40.bessel_energy import bessels_at_point
from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V85.prime23 import ball, check
from NUMERIA_P93V87.enriched import _cholesky
from NUMERIA_P93V87.localization import HEAVY
from NUMERIA_P93V87.provenance import V86_CSV_SHA, read_table
from NUMERIA_P93V88.gram import ARCH, NODES, gram_floor, identity, matrix_bounds, source
from .provenance import SOURCE_SHA, read_gram


BITS = 192
SHAPE = 12
MODES = 600
ORDER = 24
CELL_WIDTH = F(1, 16)
TARGET = F(1, 256)
RICCATI_CAP = F(51, 50)


def _at(pair):
    return arb((int(pair[0]), int(pair[1])))


def _matrix(rows):
    return arb_mat([[_at(interval[0]).union(_at(interval[1])) for interval in row] for row in rows])


def _norm(values):
    return sum((abs(v).upper()**2 for v in values), arb(0)).sqrt().upper()


def _ordinary_cells():
    raw = read_table()
    groups = []
    reader = csv.reader(io.StringIO(raw.decode("ascii")))
    check(next(reader) == ["left16", "right16", "deficit_micro"], "ordinary CSV header")
    for left, right, weight in (tuple(map(int, row)) for row in reader):
        if not groups or left > groups[-1][-1][1]+32:
            groups.append([])
        groups[-1].append((left, right, weight))
    loc = json.loads((ARCH/"localization.json").read_text())
    check(loc["exceptional_blocks"] == list(HEAVY) and loc["blocks"] == len(groups)
          and loc["table_sha256"] == sha256(raw).hexdigest(), "ordinary table identity")
    ordinary = [group for i, group in enumerate(groups) if i not in HEAVY]
    factors = loc["ordinary_young_factors"]
    check(min(factors) > 1 and len(factors) == len(ordinary), "ordinary weights")
    values = [(l, k*d) for group, k in zip(ordinary, factors, strict=True)
              for l, r, d in group if r == l+1]
    check(len(values) == 36990 and len(ordinary) == 5154, "ordinary band cardinalities")
    return values


def _riccati_pair(x):
    """Return x j_(2N-1)(x) and x j_(2N)(x), using a directed energy bound."""
    point = x.mid()
    inv = 1 / point
    sine, cosine = point.sin_cos()
    previous, current = cosine.mid(), sine.mid()
    radius = cosine.rad()+sine.rad()
    for n in range(2*MODES):
        trial = (2*n+1)*inv*current-previous
        previous, current = current, trial.mid()
        radius += trial.rad()
    # The state norm E_h=(u²+v²−huv)/(1+h/2) is preserved by the
    # exact step with coefficient h and decreases as h increases.
    final_h = (4*MODES-1)*inv
    check(final_h < 2, "oscillatory Riccati recurrence")
    point_error = radius/(1-final_h/2).sqrt()
    # On the real line |j_n|≤1 and |j_n'|≤1/2 by the Legendre integral.
    error = (point_error+x.rad()*(1+x.abs_upper()/2)).upper()
    return arb(previous, error), arb(current, error)


def _direct_source_pair(x):
    values = bessels_at_point(x.mid(), 2*MODES)
    err = arb(0, (x.rad()/2).upper())
    return x*(values[-2]+err), x*(values[-1]+err)


def _moment_data(a, src, report):
    nodes = [t for group in src for t in group["nodes"]]
    errors = [e for group in src for e in group["errors"]]
    pairs = [_direct_source_pair(a*ball(t)) for t in nodes]
    source_matrix = arb_mat(SHAPE, len(nodes))
    for i, group in enumerate(src):
        for j, values in enumerate(group["weights"]):
            for k, value in enumerate(values):
                source_matrix[4*i+j, i*NODES+k] = ball(value)
    result = []
    for parity, row in enumerate(report["parities"]):
        check(row["parity"] == parity, "V88 parity")
        sector = next(s for s in row["projected"] if s["removed_legendre_modes"] == MODES)
        lower, _, _ = gram_floor(_matrix(sector["gram_intervals"]))
        inv = lower.solve(identity(SHAPE))
        transformed = inv*source_matrix
        function_errors = inv*arb_mat(SHAPE, 1, [arb(0, ball(e).upper()) for e in errors])
        interpolation = ((2*a/arb.pi()).sqrt()*_norm(function_errors.entries())).upper()
        blocks = []
        for i, group in enumerate(src):
            first, second = arb_mat(SHAPE, NODES), arb_mat(SHAPE, NODES)
            center = group["mid"]
            radius = (group["right"]-group["left"])/2
            powers = arb_mat(NODES, ORDER)
            for j, frequency in enumerate(group["nodes"]):
                offset = ball(frequency-center)
                value = arb(1)
                for k in range(ORDER):
                    powers[j, k] = value
                    value *= offset
                jp, jn = pairs[i*NODES+j]
                for m in range(SHAPE):
                    entry = transformed[m, i*NODES+j]/arb.pi()
                    first[m, j], second[m, j] = entry*jp, entry*jn
            c, d = first*powers, second*powers
            norms = [_norm([c[m, j] for m in range(SHAPE)])+_norm([d[m, j] for m in range(SHAPE)])
                     for j in range(ORDER)]
            total = sum((_norm([first[m, j] for m in range(SHAPE)])+
                         _norm([second[m, j] for m in range(SHAPE)]) for j in range(NODES)), arb(0)).upper()
            blocks.append((center, radius, c, d, [x.upper() for x in norms], total))
        result.append((blocks, interpolation))
    return result


def _series_envelope(inverse, norms):
    total = arb(0)
    for coefficient in reversed(norms):
        total = (total+coefficient)*inverse
    return total


def _rest(radius, d_minus, d_plus, total):
    check(d_minus > radius and d_plus > radius, "ordinary and exceptional supports must be disjoint")
    b_minus = (radius/d_minus)**ORDER/(d_minus-radius)
    b_plus = (radius/d_plus)**ORDER/(d_plus-radius)
    return total*(b_minus+b_plus)


def _cell_envelope(left, blocks, interpolation):
    # The Riccati energy for j_n implies |x*j_n(x)| <= (1-n(n+1)/x²)^-1/2.
    l, r = F(left, 16), F(left+1, 16)
    total = arb(0)
    for center, radius, _, _, norms, coefficient_total in blocks:
        direct = ball(max(l-center, center-r))
        reflected = ball(l+center)
        total += (_series_envelope(1/direct, norms)+_series_envelope(1/reflected, norms)
                  +_rest(ball(radius), direct, reflected, coefficient_total))
    return (ball(RICCATI_CAP)*total+interpolation).upper()


def _selection(cells, prepared, target):
    contributions = []
    for left, weight in cells:
        bound = max(_cell_envelope(left, data, errors) for data, errors in prepared)
        contributions.append(((ball(F(weight, 16_000_000))*bound**2).upper(), left, weight))
    contributions.sort()
    tail, keep = arb(0), 0
    for cost, _, _ in contributions:
        if not tail+cost <= target:
            break
        keep += 1
        tail += cost
    selected = sorted((left, weight) for _, left, weight in contributions[keep:])
    return selected, tail.upper()


def _signed_series(inverse, reflection, parity):
    a, b = inverse, reflection
    phase = (-1)**parity
    left, right = [], []
    for _ in range(ORDER):
        left.append(a+phase*b)
        right.append(a-phase*b)
        a *= inverse
        b *= -reflection
    return arb_mat(ORDER, 1, left), arb_mat(ORDER, 1, right)


def _responses(t, u1199, u1200, prepared):
    values = []
    for parity, (blocks, interpolation) in enumerate(prepared):
        result = arb_mat(SHAPE, 1)
        remainder = arb(0)
        for center, radius, c, d, _, total in blocks:
            direct, reflected = t-ball(center), t+ball(center)
            plus, minus = _signed_series(1/direct, 1/reflected, parity)
            result += (c*plus)*u1200 - (d*minus)*u1199
            remainder += _rest(ball(radius), abs(direct).lower(), reflected.lower(), total)
        debit = arb(0, (ball(RICCATI_CAP)*remainder+interpolation).upper())
        values.append([x+debit for x in result.entries()])
    return values


def _integrate(a, selected, prepared):
    moment_matrices = [arb_mat(SHAPE, SHAPE), arb_mat(SHAPE, SHAPE)]
    root = (arb(3)/5).sqrt()/2
    nodes, weights = (-root, arb(0), root), (arb(5)/18, arb(4)/9, arb(5)/18)
    values, weighted = ([], []), ([], [])

    def flush():
        rows = len(values[0])//SHAPE
        for parity in (0, 1):
            samples = arb_mat(rows, SHAPE, values[parity])
            products = arb_mat(rows, SHAPE, weighted[parity])
            moment_matrices[parity] += samples.transpose()*products
            values[parity].clear()
            weighted[parity].clear()

    for left, mass_units in selected:
        mass = ball(F(mass_units, 16_000_000))
        middle = (arb(left)+arb(1)/2)/16
        for node, weight in zip(nodes, weights, strict=True):
            t = middle+node/16
            u1199, u1200 = _riccati_pair(a*t)
            for parity, row in enumerate(_responses(t, u1199, u1200, prepared)):
                values[parity].extend(row)
                weighted[parity].extend(x*weight*mass for x in row)
        if len(values[0]) >= 128*SHAPE:
            flush()
    if values[0]:
        flush()
    for matrix in moment_matrices:
        for i in range(SHAPE):
            for j in range(i):
                value = matrix[i,j].intersection(matrix[j,i])
                matrix[i,j] = matrix[j,i] = value
    # GL3 exact for degree 5. In the normalized basis every f_j has
    # ||(F f_j)^(k)||∞ <= sqrt(2a/pi)*a^k, hence the product bound.
    mass = sum(m for _, m in selected)
    error = (SHAPE*2*(2*a/arb.pi())*(a/16)**6*ball(F(mass, 16_000_000))/factorial(6)).upper()
    return moment_matrices, error


def _spectral_upper(matrix):
    high = max(sum((abs(matrix[i,j]).upper() for j in range(SHAPE)), arb(0)).upper()
               for i in range(SHAPE))
    low = arb(0)
    for _ in range(25):
        middle = ((low+high)/2).mid()
        block = -matrix
        for i in range(SHAPE):
            block[i,i] += middle
        try:
            _cholesky(block)
        except ArithmeticError:
            low = middle
        else:
            high = middle
    return high


def run(bits=BITS, selection_only=False):
    width, src = source()
    report = read_gram()
    check(F(report["width_exact"]) == width and report["moment_degree"] == 3
          and report["table_sha256"] == V86_CSV_SHA
          and [F(x) for x in report["source_interpolation_errors_exact"]]
          == [e for block in src for e in block["errors"]], "V88 exact source context")
    cells = _ordinary_cells()
    with ctx.workprec(bits):
        a = ball(width)
        cap = 1/(1-(2*MODES)*(2*MODES+1)/(a*4500)**2).sqrt()
        check(cap < ball(RICCATI_CAP), "Riccati energy bound on all ordinary cells")
        prepared = _moment_data(a, src, report)
        selected, omitted = _selection(cells, prepared, ball(TARGET))
        result = {
            "schema": "NUMERIA.P93V89.ORDINARY.1", "width_exact": str(width),
            "v86_csv_sha256": V86_CSV_SHA, "v88_gram_artifact_sha256": SOURCE_SHA,
            "v87_localization_sha256": sha256((ARCH/"localization.json").read_bytes()).hexdigest(),
            "working_precision_bits": bits, "removed_legendre_modes": MODES,
            "ordinary_cells": len(cells), "direct_quadrature_cells": len(selected),
            "omitted_psd_cells": len(cells)-len(selected),
            "omitted_trace_upper_dyadic": dyadic(omitted),
            "direct_cell_digest": sha256(json.dumps(selected, separators=(",",":")).encode()).hexdigest(),
            "scope": "ordinary Young-weighted deficit only, transported to the 12 Q600 directions",
            "finite_head_certified": False, "crossing_certified": False,
        }
        print(f"Selected {len(selected)} / {len(cells)} cells", flush=True)
        if not selection_only:
            matrices, error = _integrate(a, selected, prepared)
            result["active_quadrature_error_norm_upper_dyadic"] = dyadic(error)
            result["parities"] = []
            for p, m in enumerate(matrices):
                upper = _spectral_upper(m)
                result["parities"].append({
                    "parity": p, "active_gauss_gram_dyadic_intervals": matrix_bounds(m),
                    "active_gauss_spectral_upper_dyadic": dyadic(upper),
                    "full_ordinary_spectral_upper_dyadic": dyadic((upper+error+omitted).upper()),
                })
        return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=BITS)
    parser.add_argument("--selection-only", action="store_true")
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--out", type=Path)
    output.add_argument("--verify", type=Path)
    args = parser.parse_args()
    if args.verify:
        expected = json.loads(args.verify.read_text())
        check(run(expected["working_precision_bits"]) == expected, "ordinary signed replay differs")
        print(f"Verified {args.verify}")
    else:
        args.out.write_text(json.dumps(run(args.bits,args.selection_only), indent=2)+"\n")
