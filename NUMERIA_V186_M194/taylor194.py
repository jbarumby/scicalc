"""Arbitrary-width reflected moments on local disks, plus a Hurwitz cross-check."""

from fractions import Fraction as Q
from math import comb, factorial
from flint import arb, arb_series, ctx, fmpq
from NUMERIA_V186S44.moments import moments as old_moments


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def ball(value):
    return arb(fmpq(value.numerator, value.denominator))


def point(x):
    require(x.is_exact() and x.is_finite(), "finite dyadic endpoint")
    m, e = x.man_exp()
    return [str(m), int(e)]


def panels(length):
    """Exact disjoint interiors. The final interval may be arbitrarily short."""
    right = min(length, Q(1))
    yield Q(0), right
    while right < length:
        left = right
        right = min(length, 2 * left)
        yield left, right


def modulus(left):
    if left == 0:
        b = arb(3) / 4
        return (2 * (arb(5) / 8).exp() * b / b.sin()).upper()
    r = ball(left)
    return (9 * r * (-3 * r / 8).exp() / (1 - (-3 * r / 2).exp())).upper()


def polynomial(center, half, count):
    old_cap = ctx.cap
    try:
        ctx.cap = count
        z = arb_series([ball(center), ball(half)], prec=count)
        denominator = 1 - (-2 * z).exp()
        if center < Q(1, 4):
            # Avoid cancellation of the constant for very narrow windows.
            denominator[0] = -(-2 * ball(center)).expm1()
        f = 4 * z * (-z / 2).exp() / denominator
        coefficient = [f[i] for i in range(count)]
        require(all(x.is_finite() for x in coefficient), "Taylor coefficient")
        return coefficient
    finally:
        ctx.cap = old_cap


def moments(width, last, bits=192):
    """Enclose integral_0^1 F(2as) (1-s)^j ds, j=0..last, or raise."""
    require(type(width) in (int, Q) and width > 0, "positive rational width")
    require(type(last) is int and last >= 0, "moment degree")
    require(type(bits) is int and bits >= 32, "accuracy")
    length = 2 * Q(width)
    with ctx.workprec(bits + 128):
        result = [arb(0) for _ in range(last + 1)]
        target = arb((1, -bits))
        ratio = arb(2) / 3
        total_error = arb(0)
        orders = []
        for left, right in panels(length):
            center, half = (right + left) / 2, (right - left) / 2
            bound = modulus(left)
            require(0 < bound and bound.is_finite(), "contour modulus")
            count = 16
            while not 3 * bound * ratio**count < target / 8:
                count += 16
            orders.append(count)
            coeff = polynomial(center, half, count)
            # Exact integral of t^r times the Taylor polynomial on [-1,1].
            basis = [
                sum(
                    (2 * coeff[i] / (i + r + 1) for i in range(r % 2, count, 2)), arb(0)
                )
                for r in range(last + 1)
            ]
            alpha, beta = ball(1 - center / length), ball(half / length)
            for j in range(last + 1):
                result[j] += beta * sum(
                    (
                        comb(j, r) * alpha ** (j - r) * (-beta) ** r * basis[r]
                        for r in range(j + 1)
                    ),
                    arb(0),
                )
            total_error += 2 * beta * 3 * bound * ratio**count
        tail = total_error.upper()
        require(0 < tail < target / 8, "integrated Taylor tail")
        result = tuple(x + arb(0, tail) for x in result)
        radius = max(x.rad() for x in result)
        require(
            all(x.is_finite() for x in result) and radius < target, "moment enclosure"
        )
        return result, dict(
            orders=orders, tail_upper=point(tail), radius_upper=point(radius)
        )


def independent(width, last, count):
    """Reflected moments via complete gamma integrals minus exponential tails."""
    length = 2 * ball(width)
    ratio = (-2 * length).exp()
    require(0 < ratio < 1 and count > 0, "geometric tail")
    powers = []
    for r in range(last + 1):
        gamma = factorial(r + 1)
        integral = gamma * arb(r + 2).zeta(arb(1) / 4) / 2**r
        for k in range(count + 1):
            rate = arb(4 * k + 1) / 2
            x = rate * length
            series = sum((x**j / factorial(j) for j in range(r + 2)), arb(0))
            term = 4 * gamma * (-x).exp() * series / rate ** (r + 2)
            require(term > 0, "positive gamma tail")
            if k < count:
                integral -= term
            else:
                error = (term / (1 - ratio)).upper()
                integral -= arb(error / 2, error / 2)
        powers.append(integral / length ** (r + 1))
    return tuple(
        sum(((-1) ** r * comb(j, r) * powers[r] for r in range(j + 1)), arb(0))
        for j in range(last + 1)
    )


def audit():
    """Small independent checks only. No inference about the full form at large a."""
    bits, last, count = 192, 8, 32
    cases = []
    with ctx.workprec(bits + 128):
        for width in map(Q, ("1.62", "1.65", "3", "10", "100")):
            values, data = moments(width, last, bits)
            check = independent(width, last, count)
            require(
                all(x > y for x, y in zip(values, values[1:])) and values[-1] > 0,
                "strictly decreasing positive moments",
            )
            old_valid = (3 * ball(width) / 2) < arb.pi()
            if old_valid:
                old, _ = old_moments(width, last, reflected=True)
            else:
                require(3 * ball(width) / 2 > arb.pi(), "contour separation")
                try:
                    old_moments(width, last, reflected=True)
                except ArithmeticError as exc:
                    require("Taylor contour" in str(exc), "unexpected S44 failure")
                else:
                    raise ArithmeticError("S44 contour guard missing")
            for j in range(last + 1):
                interval = [values[j], check[j]]
                if old_valid:
                    interval.append(old[j])
                require(
                    all(x.is_finite() and x.rad() < arb((1, -bits)) for x in interval),
                    "independent precision",
                )
                require(
                    max(x.lower() for x in interval)
                    <= min(x.upper() for x in interval),
                    "independent intervals are disjoint",
                )
            cases.append(
                dict(
                    half_width=str(width),
                    panels=len(data["orders"]),
                    hurwitz_overlaps=last + 1,
                    s44_overlaps=last + 1 if old_valid else 0,
                    s44_contour_valid=old_valid,
                    moments=[[point(x.lower()), point(x.upper())] for x in values],
                    **data
                )
            )
    return dict(
        target_bits=bits,
        work_bits=bits + 128,
        last_degree=last,
        explicit_gamma_terms=count,
        cases=cases,
    )


if __name__ == "__main__":
    import json

    print(json.dumps(audit(), sort_keys=True, indent=2))
