"""Exact boundary defects of powers of the compressed inverse-square multiplier."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, ctx, fmpq

S37_PIN = "78ad47c48f668e8afbf62defb139025f9870978ae38f69170362eb61e8194605"


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(x):
    value = F(x)
    return arb(fmpq(value.numerator, value.denominator))


def endpoint(x):
    check(x.is_exact() and x.is_finite(), "expected finite dyadic")
    m, e = x.man_exp()
    return [str(m), int(e)]


def enclosure(x):
    return {"lower": endpoint(x.lower()), "upper": endpoint(x.upper())}


def lambda_degree(n):
    return n * (n + 1)


def square_eigenvalue(width, first):
    """The eigenvalue of the exact positive rank-one square defect."""
    check(first >= 4, "the first degree must allow two clamped double primitives")
    sep = 2 * first - 1
    return width**4 / (sep**2 * (sep - 2) * (sep + 2))


def legendre_step(width, n):
    """Column of -I^2 in the unnormalized physical Legendre basis."""
    check(n >= 2, "double primitive must be clamped")
    a2 = width**2
    return (
        (n - 2, -a2 / ((2 * n - 1) * (2 * n + 1))),
        (n, 2 * a2 / ((2 * n - 1) * (2 * n + 3))),
        (n + 2, -a2 / ((2 * n + 1) * (2 * n + 3))),
    )


def normalized_step(width, n):
    return tuple((m, ball(c) * (arb(2 * n + 1) / (2 * m + 1)).sqrt())
                 for m, c in legendre_step(width, n))


def powered_column(width, n, order, first, confined):
    column = {n: F(1)}
    for _ in range(order):
        new = {}
        for j, value in column.items():
            for m, coefficient in legendre_step(width, j):
                if not confined or m >= first:
                    new[m] = new.get(m, F(0)) + coefficient * value
        column = new
    return column


def defect_block(width, first, order):
    """Exact matrix in the first order-1 unnormalized tail coordinates."""
    check(2 <= order <= first // 2, "clamped power range")
    degrees = range(first, first + 2 * (order - 1), 2)
    columns = []
    for n in degrees:
        direct = powered_column(width, n, order, first, False)
        cut = powered_column(width, n, order, first, True)
        columns.append([direct.get(m, 0) - cut.get(m, 0) for m in degrees])
    return list(map(list, zip(*columns, strict=True)))


def path_entry(width, first, i, j):
    """Anti-diagonal entry from the unique shortest excursion below the cut."""
    result = F(1)
    for n in range(first + 2 * j, first - 2, -2):
        result *= legendre_step(width, n)[0][1]
    for n in range(first - 2, first + 2 * i, 2):
        result *= legendre_step(width, n)[-1][1]
    return result


def bounded_norm(width, first, order):
    """Uniform row-sum estimate for the two banded powers on a finite strip."""
    n_min = first - 2 * (order - 1)
    return 2 * (4 * width**2 / (2 * n_min - 1)**2)**order


def verify_order(width, first, order):
    matrix = defect_block(width, first, order)
    size = order - 1
    for i in range(size):
        m = first + 2 * i
        for j in range(size):
            n = first + 2 * j
            check(matrix[i][j] * (2 * n + 1) == matrix[j][i] * (2 * m + 1),
                  "selfadjointness in the physical Legendre metric")
            if i + j > size - 1:
                check(matrix[i][j] == 0, "boundary support")
            if i + j == size - 1:
                entry = path_entry(width, first, i, j)
                check(entry != 0 and matrix[i][j] == entry, "unique excursion")
    if order == 2:
        check(matrix[0][0] == square_eigenvalue(width, first), "rank-one coefficient")
        signature = "positive_semidefinite"
        commutes = True
    else:
        check(matrix[-1][-1] == 0 and matrix[0][-1] != 0,
              "principal 2x2 determinant is negative")
        signature = "indefinite"
        commutes = False
    raw = json.dumps([[str(x) for x in row] for row in matrix], separators=(",", ":"))
    return {"order": order, "rank": size, "first_degree": first,
            "last_supported_degree": first + 2 * (size - 1),
            "sign": signature, "commutes_with_tail_Casimir": commutes,
            "matrix_exact_digest": sha256(raw.encode()).hexdigest(),
            "norm_upper": enclosure(ball(bounded_norm(width, first, order)))["upper"]}


def bessel_response(width, n, t):
    z = ball(width) * t
    parity = n % 2
    spherical = (arb.pi() / (2 * z)).sqrt() * z.bessel_j(arb(2 * n + 1) / 2)
    return (-1)**((n - parity) // 2) * (2 * ball(width) * (2 * n + 1) / arb.pi()).sqrt() * spherical


def bessel_check(width, n, t):
    response = bessel_response(width, n, t) / t**2
    finite = sum((c * bessel_response(width, m, t) for m, c in normalized_step(width, n)), arb(0))
    check(response.overlaps(finite) and response.is_finite() and finite.is_finite(),
          "spherical Bessel recurrence and physical phase disagree")
    check(response.rel_accuracy_bits() > 16 and finite.rel_accuracy_bits() > 16,
          "Bessel recurrence comparison too wide")


def source_width(root):
    raw = (root / "NUMERIA_V186S37/evidence/ANISOTROPIC.json").read_bytes()
    check(sha256(raw).hexdigest() == S37_PIN, "authenticated S37 physical width")
    evidence = json.loads(raw)
    check(evidence["cut_per_parity"] == 1050, "fixed cut")
    return F(evidence["width_exact"])


def build(width):
    results = []
    with ctx.workprec(256):
        for p in (0, 1):
            first = 2100 + p
            norm = square_eigenvalue(width, first)
            sep = 4 * lambda_degree(first - 1) + 1
            check(norm == width**4 / (sep * (sep - 4)), "Casimir boundary formula")
            missing = normalized_step(width, first)[0][1]
            check((missing * missing).overlaps(ball(norm)), "boundary generator")
            for n in (2 + p, 8 + p, first):
                for t in (arb(1) / 2, arb(2), arb(9)):
                    bessel_check(width, n, t)
            results.append({"parity": p, "generator_basis_degree": first,
                            "generator_coefficient": enclosure(missing),
                            "rank_one_eigenvalue_and_norm_exact": str(norm),
                            "rank_one_eigenvalue_and_norm": enclosure(ball(norm)),
                            "Casimir_degree_for_denominator": first - 1,
                            "fourth_order_digamma_defect_coefficient_exact": str(-F(7, 960) * norm),
                            "verified_powers": [verify_order(width, first, r) for r in (2, 3, 4, 8, 12)],
                            "directed_Bessel_recurrence_checks": 9})
    return {"schema": "NUMERIA.V186S43.RANK_ONE_DEFECT.1", "width_exact": str(width),
            "cut_per_parity": 1050, "S37_anisotropic_sha256": S37_PIN,
            "rank_r_minus_1_for_2_le_r_le_N": True, "PSD_only_for_r_equal_2": True,
            "parities": results, "L2_certified": False, "L3_certified": False,
            "RH_certified": False}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--s37-root", type=Path, required=True)
    args = ap.parse_args()
    print(json.dumps(build(source_width(args.s37_root)), sort_keys=True, indent=2))
