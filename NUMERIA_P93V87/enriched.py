"""Directed Gram and scalar coupling tests for the augmented prime-23 basis."""

import argparse
import csv
from fractions import Fraction as F
from hashlib import sha256
import io
import json
from math import factorial
from pathlib import Path
from zipfile import ZipFile

from flint import acb, arb, arb_mat, ctx

from NUMERIA_P93V40.bessel_energy import bessels_at_point
from NUMERIA_P93V40.edge_sinc import endpoint_coefficients, endpoint_norm_squares
from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V85.bessel_tail import band_concentrations_upper
from NUMERIA_P93V85.prime23 import (
    BANDS, MODES, OMEGA, T, ball, check, prime_terms, quadrature, scalar_budget, trial_width,
)


ARCHIVE = Path(__file__).with_name("evidence") / "v86-table.zip"
TABLE_SHA256 = "01b61bdcbba51b281ba17b7bd69cc36f2b2ae4bf517ae55a5e6092b1c6847c1d"
HEAVY = (68, 175, 424)
HEAVY_YOUNG = F(13, 12)
BITS = 320


def _bounds(value):
    return [dyadic(value.lower()), dyadic(value.upper())]


def source_groups():
    """Read the pinned V86 cells, returning the selected closed frequency blocks."""
    with ZipFile(ARCHIVE) as archive:
        payload = archive.read("deficit12.csv")
        certificate = json.loads(archive.read("spectral.json"))
    check(sha256(payload).hexdigest() == TABLE_SHA256 == certificate["table_sha256"]
          and certificate["schema"] == "NUMERIA.P93V86.TWELVE_TERM_REPLAY.1"
          and certificate["status"] == "certified", "exact V86 source identity")
    groups = []
    reader = csv.reader(io.StringIO(payload.decode("ascii")))
    check(next(reader) == ["left16", "right16", "deficit_micro"], "V86 CSV header")
    end = 0
    for left, right, deficit in (tuple(map(int, row)) for row in reader):
        check(end <= left and right == left+1 and deficit > 0, "V86 cell geometry")
        if not groups or left > end+32:
            groups.append([])
        groups[-1].append((left, right, deficit))
        end = right
    check(len(groups) > max(HEAVY), "selected V86 block indices")
    return tuple(tuple((F(l, 16), F(r, 16), F(d, 10**6)) for l, r, d in groups[j])
                 for j in HEAVY)


def _primitive(a, x):
    x = ball(x)
    return x * (a*x).si() + (a*x).cos()/a


def raw_gram(a, blocks, parity):
    """Exact double-integral kernel of the step-weighted Riesz vectors."""
    primitive = {}

    def h(x):
        key = abs(x)
        if key not in primitive:
            primitive[key] = _primitive(a, key)
        return primitive[key]

    size = len(blocks)
    result = arb_mat(size, size)
    for i, source in enumerate(blocks):
        for j, other in enumerate(blocks[:i+1]):
            value = arb(0)
            for l, r, weight in source:
                for u, v, second in other:
                    difference = h(r-u)-h(l-u)-h(r-v)+h(l-v)
                    reflected = h(r+v)-h(l+v)-h(r+u)+h(l+u)
                    value += ball(weight*second)*(difference + (-1)**parity*reflected)
            result[i, j] = result[j, i] = value / arb.pi()
    return result


def edge_action(a, frequency, omega):
    """Pair the right-edge sinc kernel with cos(tx)/sqrt(pi), sin(tx)/sqrt(pi)."""
    length = 2*a
    plus, minus = length*(omega+frequency), length*(omega-frequency)
    check(minus > 0, "edge-action frequency below cutoff")
    real = (plus.si()+minus.si())/2
    # Cin(plus)-Cin(minus) = log(plus/minus)-Ci(plus)+Ci(minus).
    imag = ((plus/minus).log()-plus.ci()+minus.ci())/2
    sine, cosine = (a*frequency).sin_cos()
    normalizer = arb.pi()*arb.pi().sqrt()
    return (cosine*real+sine*imag)/normalizer, (sine*real-cosine*imag)/normalizer


def _projected_samples(a, blocks, modes, omega, edge_norm):
    """Propose dyadic Legendre projections and bound their Hilbert errors."""
    size = len(blocks)
    degree = 2*modes
    proposals = (arb_mat(size, modes), arb_mat(size, modes))
    errors, raw_edge = ([], []), ([], [])
    nodes = (-(arb(3)/5).sqrt(), arb(0), (arb(3)/5).sqrt())
    weights = (arb(5)/18, arb(4)/9, arb(5)/18)
    six_derivative = (2*a**13/(13*arb.pi())).sqrt()
    normalizers = [(-1)**(n//2)*(2*a*(2*n+1)/arb.pi()).sqrt() for n in range(degree)]
    for i, source in enumerate(blocks):
        coefficients, edge = [arb(0)]*degree, [arb(0), arb(0)]
        vector_error = arb(0)
        for left, right, multiplier in source:
            middle, radius = ball((left+right)/2), ball((right-left)/2)
            mass = ball((right-left)*multiplier)
            vector_error += 2*mass*six_derivative*radius**6/factorial(6)
            for node, weight in zip(nodes, weights, strict=True):
                frequency = middle + radius*node
                x = a*frequency
                js = bessels_at_point(x.mid(), degree-1)
                argument_error = arb(0, (x.rad()/2).upper())
                coefficient = mass*weight
                coefficients = [old+coefficient*(j+argument_error)
                                for old, j in zip(coefficients, js, strict=True)]
                values = edge_action(a, frequency, omega)
                edge = [old+coefficient*value for old, value in zip(edge, values, strict=True)]
        for p in (0, 1):
            projected = [coefficients[n]*normalizers[n] for n in range(p, degree, 2)]
            for j, value in enumerate(projected):
                proposals[p][i, j] = value.mid()
            rounding = sum((value.rad()**2 for value in projected), arb(0)).sqrt()
            errors[p].append((vector_error+rounding).upper())
            raw_edge[p].append(edge[p]+arb(0, (vector_error*edge_norm).upper()))
    return proposals, errors, raw_edge


def _corrected_gram(raw, proposal, errors):
    midpoint_gram = proposal*proposal.transpose()
    norms = [sum((x*x for x in row), arb(0)).sqrt().upper() for row in proposal.tolist()]
    size = len(errors)
    gram = arb_mat(size, size)
    for i in range(size):
        for j in range(i+1):
            error = errors[i]*norms[j] + errors[j]*norms[i] + errors[i]*errors[j]
            value = raw[i, j] - midpoint_gram[i, j] + arb(0, error.upper())
            gram[i, j] = gram[j, i] = value
    return gram


def _cholesky(gram):
    size = gram.nrows()
    lower = arb_mat(size, size)
    pivots = []
    for i in range(size):
        pivot = gram[i, i] - sum((lower[i, k]*lower[i, k] for k in range(i)), arb(0))
        check(pivot > 0, "augmented Gram has unresolved rank")
        pivots.append(pivot.lower())
        lower[i, i] = pivot.sqrt()
        for j in range(i+1, size):
            previous = sum((lower[i, k]*lower[j, k] for k in range(i)), arb(0))
            lower[j, i] = (gram[j, i]-previous)/lower[i, i]
    return lower, pivots


def _sinc_source_action(a, source, t, parity):
    """Pair the true step-integrated source with the Riesz vector at t."""
    t = ball(t)
    result = arb(0)
    for l, r, multiplier in source:
        left, right = ball(l), ball(r)
        difference = (a*(right-t)).si()-(a*(left-t)).si()
        reflected = (a*(right+t)).si()-(a*(left+t)).si()
        result += ball(multiplier)*(difference+(-1)**parity*reflected)
    return result / arb.pi()


def _true_band_rayleigh(a, source, norm, parity, terms):
    """Enclose the same direction for the pointwise true deficit of its block."""
    l, r = source[0][0], source[-1][1]
    pi = arb.pi()
    arch_lo = acb(arb(1)/4, ball(l)/2).digamma().real-pi.log()
    arch_hi = acb(arb(1)/4, ball(r)/2).digamma().real-pi.log()
    curvature = sum((c*w*w for w, c in terms), arb(0))
    # Second derivative of |<k_t,u>|² for a normalized u.
    c0, c1, c2 = ((2*a**(2*k+1)/((2*k+1)*pi)).sqrt() for k in (0, 1, 2))
    step = F(1, 256)
    average_error = (2*(c1*c1+c0*c2)*ball(step**2/24)).upper()
    lower_value, upper_value = arb(0), arb(0)
    check(l % step == r % step == 0, "fine deficit grid coverage")
    for j in range(int(l/step), int(r/step)):
        t = (j+F(1, 2))*step
        center, slope = arb(0), arb(0)
        for frequency, amplitude in terms:
            sine, cosine = (frequency*ball(t)).sin_cos()
            center += amplitude*cosine
            slope -= amplitude*frequency*sine
        variation = abs(slope)*ball(step/2)+curvature*ball(step**2/8)
        lower_d = max(arb(0), (2-arch_hi+center-variation).lower())
        upper_d = max(arb(0), (2-arch_lo+center+variation).upper())
        value = _sinc_source_action(a, source, t, parity)/norm
        square = value*value
        lower_value += lower_d*max(arb(0), (square-average_error).lower())
        upper_value += upper_d*(square+average_error).upper()
    return (lower_value*ball(step)).lower(), (upper_value*ball(step)).upper()


def _configured_head_obstruction(a, source, squared_norm, parity, terms):
    """Test the chosen sufficient head on its first normalized Riesz source."""
    check(squared_norm > 0, "normalized witness norm")
    l = ball(source[0][0])
    mass = ball(sum(((r-l)*d for l, r, d in source), F(0)))
    deficit_lower = (squared_norm/mass).lower()
    # For a frequency t<=T, the sinc difference and reflection give
    # |F_p u(t)| <= mass/(norm*pi) * (1/(l-t)+1/(l+t)).
    low_concentration = (2*mass**2/(squared_norm*arb.pi()**2)
                         *(1/(l-T)-1/(l+T))).upper()
    low_symbol = (21*low_concentration).upper()
    pole = (2*mass**2/squared_norm *
            (2*(a/2).cosh()/(l*arb.pi().sqrt()))**2).upper()
    before_young = (2+low_symbol+pole-deficit_lower).upper()
    configured = (2+low_symbol+pole-ball(HEAVY_YOUNG)*deficit_lower).upper()
    check(before_young < 0 and configured < 0, "coarse deficit witness sign")
    fine_lo, fine_hi = _true_band_rayleigh(a, source, squared_norm.sqrt(), parity, terms)
    check(fine_hi < 2 and fine_lo > 0 and fine_lo <= fine_hi,
          "refined true deficit direction")
    refined_young = (2+low_symbol+pole-ball(HEAVY_YOUNG)*fine_lo).upper()
    check(refined_young < 0, "Young inflation remains obstructed after refinement")
    return {
        "coarse_deficit_rayleigh_lower_dyadic": dyadic(deficit_lower),
        "true_local_deficit_rayleigh_interval_dyadic": [dyadic(fine_lo), dyadic(fine_hi)],
        "upper_low_symbol_cost_dyadic": dyadic(low_symbol),
        "upper_pole_cost_dyadic": dyadic(pole),
        "coarse_head_upper_before_young_dyadic": dyadic(before_young),
        "configured_head_rayleigh_upper_dyadic": dyadic(configured),
        "refined_head_upper_with_same_young_dyadic": dyadic(refined_young),
        "scope": "negative direction of the sufficient head; not a sign test for Weil's form",
    }


def run(modes=MODES, bits=BITS):
    check(type(modes) is int and modes >= 3650 and type(bits) is int and bits >= 256,
          "prime-23 mode and precision bounds")
    blocks = source_groups()
    width = trial_width()
    with ctx.workprec(bits):
        a, omega = ball(width), arb(OMEGA)
        check(a < 2 and a.exp() < 5 and 2*a*a.exp() < 16 and 4*modes-6 > 300,
              "elementary pole and Taylor tail bounds")
        terms = prime_terms()
        _, gamma, _ = scalar_budget(width, terms)
        entry_error = F(quadrature(terms)["entry_error_upper_exact"])
        edge_norm = (omega/arb.pi()).sqrt().upper()
        proposals, errors, raw_edge = _projected_samples(a, blocks, modes, omega, edge_norm)
        edge_coefficients = endpoint_coefficients(modes, width=width, omega=OMEGA)
        total_edge_norm = endpoint_norm_squares(width=width, omega=OMEGA)
        concentrations = [band_concentrations_upper(width, modes, left, right)
                          for left, right in zip(BANDS[:-1], BANDS[1:], strict=True)]
        parities = []
        for p in (0, 1):
            raw = raw_gram(a, blocks, p)
            gram = _corrected_gram(raw, proposals[p], errors[p])
            lower, pivots = _cholesky(gram)
            legendre_edge = arb_mat(modes, 1, edge_coefficients[p])
            approximate = proposals[p]*legendre_edge
            raw_pairs = arb_mat(len(blocks), 1,
                                [raw_edge[p][i]-approximate[i, 0]+arb(0, (err*edge_norm).upper())
                                 for i, err in enumerate(errors[p])])
            # If G=L L^T then the orthonormal columns are W L^-T.
            normalized = lower.solve(raw_pairs)
            gain = sum((v*v for v in normalized.entries()), arb(0))
            gain_lower = max(arb(0), gain.lower())
            base_gain = sum((v*v for v in edge_coefficients[p]), arb(0))
            tail = (total_edge_norm[p] - base_gain.lower() - gain_lower).upper()
            check(tail > 0 and gain.upper() >= 0, "edge orthogonal complement norm")
            concentration = sum((value[p] for value in concentrations), arb(0))
            low = (21*concentration).upper()
            edge = (gamma*gain.upper().sqrt()*tail.sqrt()).upper()
            pole = (arb(2)**-299).upper()
            mixed_low = (21*concentration.sqrt()).upper()
            mixed_edge = (gamma*gain.upper().sqrt()*base_gain.upper().sqrt()).upper()
            mixed_pole = (2*(5*arb(2)**-300).sqrt()).upper()
            parities.append({
                "parity": p,
                "projected_gram_dyadic_intervals": [[_bounds(gram[i, j]) for j in range(gram.ncols())]
                                                    for i in range(gram.nrows())],
                "gram_cholesky_pivots_lower_dyadic": [dyadic(v) for v in pivots],
                "legendre_projection_error_upper_dyadics": [dyadic(v) for v in errors[p]],
                "orthonormal_direction_edge_actions_dyadic_intervals": [_bounds(x) for x in normalized.entries()],
                "low_symbol_new_to_outer_cross_norm_upper_dyadic": dyadic(low),
                "edge_new_to_outer_cross_norm_upper_dyadic": dyadic(edge),
                "pole_new_to_outer_cross_norm_upper_dyadic": dyadic(pole),
                "sum_new_to_outer_cross_norm_upper_dyadic": dyadic((low+edge+pole).upper()),
                "low_symbol_legendre_to_new_cross_norm_upper_dyadic": dyadic(mixed_low),
                "edge_legendre_to_new_cross_norm_upper_dyadic": dyadic(mixed_edge),
                "pole_legendre_to_new_cross_norm_upper_dyadic": dyadic(mixed_pole),
                "sum_legendre_to_new_cross_norm_upper_dyadic": dyadic((mixed_low+mixed_edge+mixed_pole).upper()),
                "configured_head_witness": _configured_head_obstruction(a, blocks[0], raw[0, 0], p, terms),
            })
    return {
        "schema": "NUMERIA.P93V87.ENRICHED_BASIS.1",
        "source_table_sha256": TABLE_SHA256,
        "width_exact": str(width),
        "cut_per_parity": modes,
        "added_orthonormal_directions_per_parity": len(blocks),
        "block_indices": list(HEAVY),
        "heavy_young_factor_exact": str(HEAVY_YOUNG),
        "source_cell_counts": [len(block) for block in blocks],
        "working_precision_bits": bits,
        "augmented_gl120_error_norm_upper_exact": str((modes+len(blocks))*entry_error),
        "parities": parities,
        "scope": "basis and low-symbol/pole/edge terms only, conditional on the proposed localization",
        "head_mounted": False,
        "crossing_certified": False,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--modes", type=int, default=MODES)
    parser.add_argument("--bits", type=int, default=BITS)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--out", type=Path)
    output.add_argument("--verify", type=Path)
    args = parser.parse_args()
    if args.verify:
        old = json.loads(args.verify.read_text())
        check(old == run(old["cut_per_parity"], old["working_precision_bits"]),
              "augmented basis directed replay differs")
        print(f"Verified {args.verify}")
    else:
        args.out.write_text(json.dumps(run(args.modes, args.bits), indent=2)+"\n")
