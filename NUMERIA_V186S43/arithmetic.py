"""Exact Casimir displacement of clipped prime shifts and angular recoupling."""

import argparse
from fractions import Fraction as F
from functools import lru_cache
import json
from math import factorial, prod
from pathlib import Path

from flint import arb, ctx, fmpq, fmpq_mat, fmpq_poly, fmpz
from NUMERIA_V186S41.angular_gaunt import (
    S37_WIDTH,
    angular_ladder,
    clebsch_gordan,
    coefficients,
    gaunt_legendre,
    gauss_check,
    radical,
    sign_pow,
    valid_triple,
    wigner_3j,
)
from NUMERIA_V186S42.correlation import correlation


PRIME_POWERS = ((2, 2), (3, 3), (4, 2), (5, 5), (7, 7), (8, 2),
                (9, 3), (11, 11), (13, 13), (16, 2), (17, 17), (19, 19), (23, 23))


def rational(x):
    x = F(x)
    return fmpq(x.numerator, x.denominator)


def horner(coeffs, x):
    result = 0 * x
    for coefficient in reversed(coeffs):
        a = arb(rational(coefficient)) if isinstance(x, arb) else coefficient
        result = result * x + a
    return result


@lru_cache(maxsize=None)
def legendre(n):
    return fmpq_poly([rational(c) for c in coefficients(n)])


def eigenvalue(n):
    return n * (n + 1)


def derivative_coefficients(n):
    return tuple((i + 1) * c for i, c in enumerate(coefficients(n)[1:]))


def derivative_modes(n):
    return tuple((i, 2 * i + 1) for i in range((n - 1) % 2, n, 2))


def shift_boundary(n, m, y):
    return y * (2 - y) * (horner(derivative_coefficients(m), 1 - y)
                         + sign_pow(m) * horner(derivative_coefficients(n), y - 1))


def coordinate_convolution(i, j, y, r):
    value = (i + 1) * r(i + 1, j, y)
    if i:
        value += i * r(i - 1, j, y)
    return value / (2 * i + 1)


@lru_cache(maxsize=None)
def convolution(n, m, y):
    return horner(correlation(m, n), y)


def displacement(n, m, y, r=convolution):
    result = shift_boundary(n, m, y)
    for i, ci in derivative_modes(n):
        for j, cj in derivative_modes(m):
            result += ci * cj * (y * y * r(i, j, y)
                                - 2 * y * coordinate_convolution(i, j, y, r))
    return result


def integrate(poly, lo, hi):
    anti = poly.integral()
    return anti(rational(hi)) - anti(rational(lo))


def shifted_polynomial(n, shift):
    return legendre(n)(fmpq_poly([rational(shift), 1]))


def clipped_intersection(*shifts):
    lo = max(-1 + s for s in shifts)
    hi = min(1 + s for s in shifts)
    return (lo, hi) if lo < hi else None


def pair_displacement(n, m, y, z):
    """Check Green's identity for S_y^* S_z, using independent polynomial algebra."""
    interval = clipped_intersection(0, -y, -y + z)
    if interval is None:
        return True
    lo, hi = interval
    shift = y - z
    x = fmpq_poly([0, 1])
    f, g = shifted_polynomial(m, shift), legendre(n)
    fp, gp = f.derivative(), g.derivative()
    w, translated_w = 1 - x**2, 1 - (x + rational(shift))**2
    boundary = g * translated_w * fp - f * w * gp
    return ((eigenvalue(n) - eigenvalue(m)) * integrate(f * g, lo, hi)
            == boundary(rational(hi)) - boundary(rational(lo))
            + integrate((w - translated_w) * fp * gp, lo, hi))


def pair_gram(n, m, shifts):
    total = fmpq(0)
    for y, weight_y in shifts:
        for z, weight_z in shifts:
            interval = clipped_intersection(0, -y, -y + z)
            if interval is not None:
                total += rational(weight_y * weight_z) * integrate(
                    legendre(n) * shifted_polynomial(m, y - z), *interval)
    return total


def piecewise_gram(n, m, shifts):
    breakpoints = sorted({F(-1), F(1)} | {
        point for y, _ in shifts for point in (y - 1, y + 1) if -1 < point < 1})
    total = fmpq(0)
    for lo, hi in zip(breakpoints, breakpoints[1:]):
        mid = (lo + hi) / 2
        terms = [(y, weight) for y, weight in shifts if abs(mid - y) < 1]
        left = sum((rational(weight) * shifted_polynomial(n, -y)
                    for y, weight in terms), fmpq_poly())
        right = sum((rational(weight) * shifted_polynomial(m, -y)
                     for y, weight in terms), fmpq_poly())
        total += integrate(left * right, lo, hi)
    return total


def dyadic(x):
    mantissa, exponent = x.man_exp()
    return [str(mantissa), int(exponent)]



def physical_gram_checks(physical):
    """Replay the same full Gram via clipped shifts and squared functions."""
    shifts = [(sign * y, weight) for y, weight in physical for sign in (-1, 1)]
    breakpoints = [arb(-1), arb(1)]
    for y, _ in shifts:
        breakpoints.append(y - 1 if y > 0 else y + 1)
    breakpoints.sort(key=lambda x: x.mid())
    intervals = []
    for lo, hi in zip(breakpoints, breakpoints[1:]):
        if not lo < hi:
            raise ArithmeticError("uncertified order of physical breakpoints")
        mid = (lo + hi) / 2
        selected = []
        for y, weight in shifts:
            distance = (mid - y).abs_upper()
            if distance < 1:
                selected.append((y, weight))
            elif not (mid - y).abs_lower() > 1:
                raise ArithmeticError("ambiguous active shift")
        intervals.append((lo, hi, selected))
    pairs = []
    for y, left_weight in shifts:
        for z, right_weight in shifts:
            lo = arb(0).max(-y).max(-y + z) - 1
            hi = arb(0).min(-y).min(-y + z) + 1
            if lo < hi:
                pairs.append((lo, hi, y - z, left_weight * right_weight))
            elif not hi < lo:
                raise ArithmeticError("ambiguous intersection of physical clips")

    @lru_cache(maxsize=None)
    def quadrature(order):
        return tuple(arb.legendre_p_root(order, node, weight=True)
                     for node in range(order))

    def polynomial_integral(lo, hi, n, m, integrand):
        middle, scale = (lo + hi) / 2, (hi - lo) / 2
        return scale * sum((weight * integrand(middle + scale * node)
                            for node, weight in quadrature((n + m + 2) // 2)), arb(0))

    checks = 0
    for n in range(4):
        for m in range(4):
            by_pairs = sum((weight * polynomial_integral(
                lo, hi, n, m, lambda x: x.legendre_p(n) * (x + shift).legendre_p(m))
                            for lo, hi, shift, weight in pairs), arb(0))
            by_pieces = sum((polynomial_integral(
                lo, hi, n, m,
                lambda x: prod(sum((weight * (x - y).legendre_p(k)
                                    for y, weight in selected), arb(0)) for k in (n, m)))
                            for lo, hi, selected in intervals), arb(0))
            if not by_pairs.overlaps(by_pieces):
                raise ArithmeticError("physical Gram routes are disjoint")
            checks += 1
    return {"entry_overlaps": checks, "nonempty_ordered_shift_pairs": len(pairs),
            "piecewise_intervals": len(intervals), "maximum_gauss_order": 4}


def arb_records(modes=8):
    with ctx.workprec(512):
        width = arb(rational(S37_WIDTH))
        physical = [(arb(q).log() / width,
                     arb(p).log() / arb(q).sqrt()) for q, p in PRIME_POWERS]
        if any(not (0 < y < 2 and weight > 0) for y, weight in physical):
            raise ArithmeticError("historical width and shift premises")
        checks = 0
        for y, _ in physical:
            @lru_cache(maxsize=None)
            def r_ball(n, m, _):
                return horner(correlation(m, n), y)
            for n in range(modes):
                for m in range(modes):
                    direct = (eigenvalue(n) - eigenvalue(m)) * r_ball(n, m, None)
                    reconstructed = displacement(n, m, y, lambda i, j, _: r_ball(i, j, None))
                    if not direct.overlaps(reconstructed):
                        raise ArithmeticError("physical shift disjoint in Arb")
                    checks += 1
        witnesses = {}
        for n, m, parity in ((0, 2, "even"), (1, 3, "odd")):
            minor_entry = ((arb(2 * n + 1) * arb(2 * m + 1)).sqrt()
                           * sum((weight * shift_boundary(n, m, y)
                                  for y, weight in physical), arb(0)))
            if minor_entry.contains(0):
                raise ArithmeticError("rank-two boundary witness not separated from zero")
            witnesses[parity] = {"degrees": [n, m],
                                 "entry_lower": dyadic(minor_entry.lower()),
                                 "entry_upper": dyadic(minor_entry.upper()),
                                 "rank": 2}
        return {"modes_tested": modes, "precision_bits": 512, "overlaps": checks,
                "rank_witnesses": witnesses, "physical_full_gram": physical_gram_checks(physical),
                "shift_23_lower": dyadic(physical[-1][0].lower()),
                "shift_23_upper": dyadic(physical[-1][0].upper())}


def displacement_evidence():
    shifts = ((F(-1, 2), F(2, 5)), (F(-1, 3), F(7, 8)),
              (F(1, 3), F(7, 8)), (F(1, 2), F(2, 5)))
    checks, pair_checks, gram_checks = 0, 0, 0
    for y in (F(1, 2), F(2, 3), F(5, 4)):
        for n in range(10):
            for m in range(10):
                direct = (eigenvalue(n) - eigenvalue(m)) * convolution(n, m, y)
                if direct != displacement(n, m, y):
                    raise ArithmeticError("rational Casimir displacement")
                checks += 1
    for n in range(7):
        for m in range(7):
            if pair_gram(n, m, shifts) != piecewise_gram(n, m, shifts):
                raise ArithmeticError("rational arithmetic Gram")
            gram_checks += 1
            for y, _ in shifts:
                for z, _ in shifts:
                    if not pair_displacement(n, m, y, z):
                        raise ArithmeticError("rational displacement of Gram kernel")
                    pair_checks += 1
    ranks = []
    for dimension in (4, 8, 12):
        sectors = []
        for parity in range(2):
            modes = list(range(parity, 2 * dimension, 2))
            y = F(1, 2)
            bare = fmpq_mat([
                [rational((eigenvalue(n) - eigenvalue(m)) * convolution(n, m, y))
                 for m in modes] for n in modes])
            boundary = fmpq_mat([[rational(shift_boundary(n, m, y))
                                  for m in modes] for n in modes])
            sectors.append({"parity": parity, "bare_rank": int(bare.rank()),
                            "boundary_rank": int(boundary.rank())})
        ranks.append({"dimension_per_parity": dimension, "sectors": sectors})
    return {"method": "S42 integer convolution and independent exact polynomial integration",
            "width_exact": str(S37_WIDTH), "cut_per_parity": 1050,
            "powers_and_bases": [list(pair) for pair in PRIME_POWERS],
            "rational_displacement_checks": checks, "rational_gram_checks": gram_checks,
            "rational_pair_displacement_checks": pair_checks,
            "experimental_rational_displacement_ranks": ranks,
            "physical_crosschecks": arb_records(),
            "exact_full_gram_restricted_shift_bound": (2 * len(PRIME_POWERS))**2,
            "L2_certified": False, "L3_certified": False, "RH_certified": False}


def triangle_square(a, b, c):
    return F(factorial(a + b - c) * factorial(a - b + c) * factorial(-a + b + c),
             factorial(a + b + c + 1))


def wigner_6j(a, b, c, d, e, f):
    """Integer Racah formula, stored as (sign, exact square)."""
    triples = ((a, b, c), (a, e, f), (d, b, f), (d, e, c))
    if not all(valid_triple(*triple) for triple in triples):
        return 0, F(0)
    lower = tuple(sum(triple) for triple in triples)
    upper = (a + b + d + e, a + c + d + f, b + c + e + f)
    racah = sum((F(sign_pow(z) * factorial(z + 1),
                   prod(factorial(z - k) for k in lower)
                   * prod(factorial(k - z) for k in upper))
                 for z in range(max(lower), min(upper) + 1)), F(0))
    return radical(racah, prod(triangle_square(*triple) for triple in triples))


@lru_cache(maxsize=None)
def canonical_radical(sign, square):
    """Express sign*sqrt(square) as one canonical squarefree radical."""
    if sign == 0:
        return 1, F(0)
    squarefree, scale = 1, 1
    for p, exponent in fmpz(square.numerator * square.denominator).factor():
        prime = int(p)
        squarefree *= prime ** (exponent % 2)
        scale *= prime ** (exponent // 2)
    return squarefree, F(sign * scale, square.denominator)


def cg_overlap(a, b, d, e, c, f, total_m):
    result = {}
    for ma in range(-a, a + 1):
        for mb in range(-b, b + 1):
            md = total_m - ma - mb
            if abs(md) > d:
                continue
            factors = (clebsch_gordan(a, b, c, ma, mb, ma + mb),
                       clebsch_gordan(c, d, e, ma + mb, md, total_m),
                       clebsch_gordan(b, d, f, mb, md, mb + md),
                       clebsch_gordan(a, f, e, ma, mb + md, total_m))
            root, coefficient = canonical_radical(prod(s for s, _ in factors),
                                                  prod(q for _, q in factors))
            result[root] = result.get(root, F(0)) + coefficient
    return {root: coefficient for root, coefficient in result.items() if coefficient}


def recoupling(a, b, d, e, c, f, total_m):
    sign, square = wigner_6j(a, b, c, d, e, f)
    root, coefficient = canonical_radical(
        sign_pow(a + b + d + e) * sign, square * (2 * c + 1) * (2 * f + 1))
    expected = {root: coefficient} if coefficient else {}
    return cg_overlap(a, b, d, e, c, f, total_m) == expected


def angular_evidence():
    gaunt_count, derivative_count, recoupling_count = 0, 0, 0
    for n in range(15):
        derivative = sum((coefficient * legendre(i) for i, coefficient in derivative_modes(n)),
                         fmpq_poly())
        if derivative != legendre(n).derivative():
            raise ArithmeticError("Legendre derivative ladder")
        derivative_count += 1
    for a in range(6):
        for b in range(6):
            projection = sum((rational(F(2*c + 1, 2) * gaunt_legendre(a, b, c)) * legendre(c)
                              for c in range(abs(a - b), a + b + 1)), fmpq_poly())
            if projection != legendre(a) * legendre(b):
                raise ArithmeticError("Gaunt product and rational polynomial disagree")
            gaunt_count += 1
    for a, b, d, e in ((1, 1, 1, 1), (2, 1, 1, 2), (2, 2, 1, 2)):
        for c in range(abs(a - b), a + b + 1):
            for f in range(abs(b - d), b + d + 1):
                if not all((valid_triple(c, d, e), valid_triple(a, f, e))):
                    continue
                for total_m in (0, e):
                    if not recoupling(a, b, d, e, c, f, total_m):
                        raise ArithmeticError("Racah 6j and Clebsch–Gordan overlap disagree")
                    recoupling_count += 1
    if (wigner_6j(1, 1, 1, 1, 1, 1) != (1, F(1, 36))
            or wigner_3j(1, 1, 1, 0, 0, 0)[0] != 0
            or angular_ladder(4, 4, 1) != 0
            or convolution(0, 2, F(1, 2)) == 0):
        raise ArithmeticError("angular selection controls")
    gauss = [gauss_check(*indices) for indices in ((1, 2, 3), (4, 4, 4), (2, 3, 4))]
    return {"gaunt_products_exact": gaunt_count, "legendre_ladders_exact": derivative_count,
            "gaunt_arb_gauss_checks": gauss,
            "cg_wigner_6j_recoupling_checks_exact": recoupling_count,
            "wigner_6j_all_ones_exact": "1/6",
            "arithmetic_violates_angular_selection_example": {
                "degrees": [0, 2], "shift_exact": "1/2",
                "unnormalized_entry_exact": str(convolution(0, 2, F(1, 2)))},
            "operator": "Casimir on dimensionless Legendre coordinates",
            "angular_selection_transferred_to_prime_shifts": False,
            "L2_certified": False, "L3_certified": False, "RH_certified": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, default=Path("."))
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for name, evidence in (("ARITHMETIC_DISPLACEMENT.json", displacement_evidence),
                           ("ANGULAR_COUPLING.json", angular_evidence)):
        result = evidence()
        (args.out_dir / name).write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
        print(name, "verified")


if __name__ == "__main__":
    main()
