"""Rectangular Schur tests, separation by xi and a directed prime-power sweep.

No unverified zeros, matrix results or prior JSON files are inputs.
"""

from array import array
from heapq import merge
from fractions import Fraction as Q
from math import isqrt
import sys

import flint
from flint import acb, acb_series, arb, ctx

BITS, GRID = 384, 192
LAST, LIMIT = 15, 17_000_000


def need(condition, message):
    if not condition:
        raise ArithmeticError(message)


def box(x):
    """Require a strict enclosure between adjacent dyadics, or exact zero."""
    if x == 0:
        return {"lo": ["0", 0], "hi": ["0", 0]}
    need(x.is_finite() and x.rad() < arb((1, -GRID - 20)), "wide enclosure")
    z = x * (1 << GRID)
    k = int(z.lower().floor().unique_fmpz())
    need(k < z < k + 1, "undecided enclosure")
    return {"lo": [str(k), -GRID], "hi": [str(k + 1), -GRID]}


def xi_filter(length):
    """Isolate a simple zero by opposite signs, independently of zero counts."""

    def prefactor(z):
        return z * (z - 1) * acb(arb.pi()) ** (-z / 2) * (z / 2).gamma() / 2

    # A 256-bit dyadic interval. Witnesses are checked directly on the line.
    k = int((acb.zeta_zero(1).imag * (1 << 256)).floor().unique_fmpz())
    lo, hi = arb((k, -256)), arb((k + 1, -256))
    endpoints = [acb(arb(1) / 2, t) for t in (lo, hi)]
    values = [prefactor(r) * r.zeta() for r in endpoints]
    need(
        14 < lo < hi < 15
        and values[0].real * values[1].real < 0
        and all(v.imag.contains(0) for v in values),
        "xi signs",
    )
    t = lo.union(hi)
    z = acb(arb(1) / 2, t)
    previous = ctx.cap
    try:
        ctx.cap = 2
        prime = acb_series([z, 1], prec=2).zeta()[1]
    finally:
        ctx.cap = previous
    derivative = abs(prefactor(z) * prime)
    K = 4 * (length * t / 2).sin() ** 2 / (length * t * t)
    mass = -arb.pi() ** (-arb(1) / 4) * (arb(1) / 4).gamma() * (arb(1) / 2).zeta() / 8
    p = arb.pi()
    contraction = (1 / p + 3 / (2 * p**2) + 1 / p**3) / (2 * (1 - 3 / (2 * p)))
    lower = K * derivative / mass
    need(
        derivative > 0
        and K > 0
        and 0 < mass < 1
        and contraction < arb(1) / 2
        and lower > arb("0.00002976"),
        "xi filter",
    )
    return dict(
        zero=box(t),
        bracket=[[str(k), -256], [str(k + 1), -256]],
        sign_left=1 if values[0].real > 0 else -1,
        sign_right=1 if values[1].real > 0 else -1,
        primitive_factor=box(contraction),
        derivative=box(derivative),
        K=box(K),
        mass=box(mass),
        linear_lower=box(lower),
    )


def remote_constants():
    """Check the worst ratio on D >= 219/50."""
    D = arb(219) / 50
    x = D + 490
    h = (-x).exp()
    b = D - 1
    atom = 4 * arb(2).log() * (1 + b + h)
    kernel = arb.pi() / 2 + (b * h).sqrt() * (1 + 2 * (D / 2).exp())
    norm_factor = (arb(13).sqrt() + arb("1.6") / D.sqrt()) ** 2
    semigroup = (arb(9) * 91 / 8).exp() * 9 / (2 * arb.pi())
    bracket = 10 + (6 + x / 2) * (-D / 2).exp()
    low = 1600 * arb(-387).exp() * 2**536
    need(
        atom < 13
        and kernel < arb("1.6")
        and 4 + 8 * arb(2).log() < 10
        and b + arb(2).log() + 1 < 6
        and norm_factor < 20
        and semigroup < arb(103).exp()
        and bracket < 40
        and low < arb("0.001")
        and 48 * D * D > x,
        "remote strip",
    )
    return dict(
        old_length="169/50",
        old_floor_bits=536,
        increment_exponent_offset=490,
        energy_split=40,
        restricted_floor_bits=537,
        gap_included=False,
        chebyshev=box(atom),
        kernel=box(kernel),
        norm_factor=box(norm_factor),
        log_semigroup=box(semigroup.log()),
        pointwise_ratio=box(bracket),
        low_cost=box(low),
    )


def bases(n):
    """Prime-power enumeration by smallest prime bases."""
    primes = bytearray([1]) * (n + 1)
    for p in range(2, isqrt(n) + 1):
        if primes[p]:
            primes[p * p :: p] = bytes((n - p * p) // p + 1)
    table = array("I", [0]) * (n + 1)
    for p in range(2, n + 1):
        if primes[p]:
            q = p
            while q <= n:
                need(not table[q], "repeated power")
                table[q] = p
                q *= p
    return table


def diagonal(length, H):
    """Hurwitz evaluation of the rectangle diagonal with explicit exponential tail."""
    need(5 < length.exp() < 6, "diagonal support")
    result = (arb(1) / 4).digamma() - arb.pi().log() + 2 * H
    for q, p in ((2, 2), (3, 3), (4, 2), (5, 5)):
        result -= 2 * arb(p).log() * (1 - arb(q).log() / length) / arb(q).sqrt()
    n = 72
    z = arb(2).zeta(arb(1) / 4) / 4
    for j in range(n):
        s = arb(4 * j + 1) / 2
        z -= (-s * length).exp() / s**2
    s = arb(4 * n + 1) / 2
    tail = (-s * length).exp() / (s**2 * (1 - (-2 * length).exp()))
    result += 2 * (z + arb(0, tail.upper())) / length
    need(arb("0.08315552") < result < arb("0.08315553"), "rectangle diagonal")
    return result


def triangle_events(table, length, side, stop):
    """Moving prefix of the prime powers, sorted by log(q)+side*length."""
    multiplier = (-side * length / 2).exp()
    offset = side * length
    for q, p in enumerate(table):
        if p:
            u = arb(q).log()
            x = u + offset
            if x > stop:
                break
            need(x < stop, "power cutoff")
            root = arb(q).sqrt()
            w = (u if q == p else arb(p).log()) / root
            yield x, side, q, w, u * w, root / multiplier


def decay(length):
    """Precompute coefficients of J_* and return a geometric-tail evaluator."""
    coeff = []
    for j in range(1, 2049):
        s = arb(4 * j + 1) / 2
        coeff.append((1 - (-s * length).exp()) ** 2 / (length * s * s))
    tol = arb((1, -244))
    c = (length / 2).exp()

    def at(root):
        y = c / root
        ratio = y**4
        need(0 < ratio < 1, "rectangle separation")
        power = y * ratio
        z = arb(0)
        bound = tol * (1 - ratio)
        for v in coeff:
            z += v * power
            power *= ratio
            if power < bound:
                return z + arb(0, tol)
        raise ArithmeticError("J_star truncation")

    return at


def sweep(table, length, H, S):
    """Exact trapezoid weights. The old files never enter these prefix sums."""
    stop = (arb(len(table) - 1).log() - length + LAST) / 2
    need(LAST < stop < arb(len(table)).log() - length, "incomplete sieve")
    marks = [(length, 0, 0, None, None, (length / 2).exp())]
    for t in (10, LAST):
        marks.append((arb(t), t, 0, None, None, (arb(t) / 2).exp()))
    events = merge(
        *(triangle_events(table, length, i, stop) for i in (-1, 0, 1)),
        marks,
        key=lambda v: v[0].mid(),
    )
    mass = [arb(0)] * 3
    moment = [arb(0)] * 3
    pmass = [arb(0)] * 3
    pmoment = [arb(0)] * 3
    inv = 1 / length

    def evaluate(x, m, b):
        return (
            m[0] - m[2] + inv * (x * (m[0] - 2 * m[1] + m[2]) - b[0] + 2 * b[1] - b[2])
        )

    star = decay(length)
    previous = arb(-2)
    prev_knot = length
    current = None
    first_prime_limit = last_margin = continuous = None
    traps = weight = plus = minus = cost_p = cost_m = arb(0)
    count = num_pos = pos_d = prime_count = 0
    prime_min = argmin = None
    rows = []
    next_T = 2
    checking = False
    lower = upper = None
    panels = contacts = 0
    ell10 = arb(10) - length
    major = (-5 * ell10 / 2).exp() / (
        length * (arb(5) / 2) ** 2 * (1 - (-2 * ell10).exp())
    )
    for x, side, q, w, u, root in events:
        need(x > previous, "event order")
        if q:
            i = side + 1
            mass[i] += w
            moment[i] += u
            if table[q] == q:
                pmass[i] += w
                pmoment[i] += u
        if x > length or (not q and not side):
            baseline = H * root
            is_center = q and not side and table[q] == q and x < LAST
            if is_center or (not q and side in (0, LAST)):
                value = baseline - evaluate(x, pmass, pmoment)
                if first_prime_limit is not None:
                    d = baseline * (x - first_prime_limit) ** 2 / 32
                    seg = (min(value.lower(), last_margin.lower()) - d).lower()
                    continuous = seg if continuous is None else min(continuous, seg)
                first_prime_limit, last_margin = x, value
            if checking or side or not q:
                B = baseline - evaluate(x, mass, moment)
                if checking:
                    loss = baseline * (x - previous) ** 2 / 32
                    lower = min(
                        lower, (min(prev_B.lower(), B.lower()) - loss - major).lower()
                    )
                    upper = max(upper, B.upper())
                    panels += 1
                prev_B = B
            if not q:
                if side == 10:
                    checking = True
                    lower = B.lower()
                    upper = B.upper()
                if side == LAST:
                    checking = False
                    contacts = panels
            elif not side:
                if is_center:
                    prime_count += 1
                    need(value > 0, "negative prime-only margin")
                    if prime_min is None or value < prime_min:
                        prime_min, argmin = value, q
                    else:
                        need(value > prime_min, "prime minimum")
            else:
                if current is not None:
                    knot, B0, D = current
                    a = (x - prev_knot) / 2
                    need(
                        a > 0 and (B0 < 0 or B0 > 0) and (D < 0 or D > 0) and D < B0,
                        "signed node",
                    )
                    traps += a * B0 if B0 > 0 else 0
                    weight += a
                    plus += a * D if D > 0 else 0
                    minus -= a * D if D < 0 else 0
                    sq = a * D**2
                    if D > 0:
                        cost_p += sq
                    else:
                        cost_m += sq
                    count += 1
                    num_pos += int(B0 > 0)
                    pos_d += int(D > 0)
                    if x > next_T:
                        need(knot < next_T < x and x < next_T + 1, "cutoff predecessor")
                        need(
                            0 < plus < traps and 0 <= minus and weight > 0,
                            "signed sums",
                        )
                        need(
                            weight * cost_p > plus**2 and weight * cost_m >= minus**2,
                            "Cauchy",
                        )
                        rows.append(
                            dict(
                                T=next_T,
                                nodes=count,
                                positive=num_pos,
                                D_positive=pos_d,
                                A=box(traps),
                                weight=box(weight),
                                midpoint=box((x + knot) / 2),
                                D_plus=box(plus),
                                D_minus=box(minus),
                                cost_plus=box(cost_p / S),
                                cost_minus=box(cost_m / S),
                            )
                        )
                        if next_T == LAST:
                            break
                        next_T += 1
                    prev_knot = knot
                current = x, B, B - star(root)
        previous = x
    need(
        len(rows) == LAST - 1 and contacts > 0 and lower is not None, "missing interval"
    )
    floor = S - max(-lower, upper)
    need(floor > 0 and continuous > 0, "two-rectangle or prime margin")
    return dict(
        values=rows,
        prime_centers=dict(
            stop=LAST,
            count=prime_count,
            argmin=argmin,
            minimum=box(prime_min),
            continuous_lower=box(continuous)["lo"],
        ),
        continuation=dict(
            start=10,
            end=LAST,
            panels=contacts,
            j_tail=box(major),
            lower=box(lower),
            upper=box(upper),
            floor=box(floor),
            dimension=2,
            full_window=False,
        ),
    )


def relative_exponential(x):
    return x.expm1() / x


def exponential_moments(half_rates, coefficients, width):
    """Average and mean square of a finite sum on a panel, rates in half units."""
    pairs = list(zip(half_rates, coefficients, strict=True))
    averages = {0: arb(1)}

    def average(k):
        if k not in averages:
            averages[k] = relative_exponential(k * width / 2)
        return averages[k]

    linear = sum(v * average(k) for k, v in pairs)
    quadratic = sum(v * w * average(k + j) for k, v in pairs for j, w in pairs)
    major = sum(abs(v) for k, v in pairs) * (width / 2).exp()
    return linear, quadratic, major


def strip(length, S, table, start, size):
    """Directed norm of J* M^-1 J for a left rectangle against the whole new strip."""
    L = arb(start) / 100
    h = arb(size) / 100 if size else (-48 * (L + 1) ** 2).exp()
    n = 56
    need(L > length and 0 < h < arb(2).log() and L + h < arb(32).log(), "strip domain")
    # Partition at every entry and exit of an arithmetic shift.
    weights = []
    cuts = [arb(0), h]
    for q in range(2, 32):
        if table[q]:
            u = arb(q).log()
            w = arb(table[q]).log() / arb(q).sqrt()
            weights.append((q, u, w))
            for v in (u - L, u + length - L):
                if 0 < v < h:
                    cuts.append(v)
                else:
                    need(v < 0 or v > h, "undecided contact")
    cuts.sort(key=lambda x: x.mid())
    rates = [0, 1] + [-4 * j - 1 for j in range(1, n + 1)]
    slopes = [arb(-k) / 2 for k in rates[2:]]
    shifted = [-(1 - (-a * length).exp()) / a for a in slopes]
    leading = 2 * (1 - (-length / 2).exp())
    linear = quadratic = arb(0)
    active = []
    omitted = arb(4 * n + 5) / 2
    tail = (-omitted * (L - length)).exp() / (omitted * (1 - (-2 * (L - length)).exp()))
    for x, y in zip(cuts, cuts[1:]):
        need(x < y, "panel order")
        u = L + (x + y) / 2
        atoms = arb(0)
        selected = []
        for q, r, w in weights:
            if r < u < r + length:
                atoms += w
                selected.append(q)
            else:
                need(r > u or r + length < u, "panel membership")
        active.append(selected)
        coeff = [-atoms, leading * ((L + x) / 2).exp()] + [
            c * (-a * (L + x - length)).exp()
            for c, a in zip(shifted, slopes, strict=True)
        ]
        mean, square, major = exponential_moments(rates, coeff, y - x)
        linear += ((y - x) / h) * (mean + arb(0, tail.upper()))
        quadratic += ((y - x) / h) * (
            square + arb(0, (tail * (2 * major + tail)).upper())
        )
    # Independent integral of each oriented translation, without panel membership.
    atomic = arb(0)
    for q, r, w in weights:
        left, right = max(arb(0), r - L), min(h, r + length - L)
        if right > left:
            atomic += w * ((right - left) / h)
        else:
            need(right < left, "ambiguous contact")
    check = leading * (L / 2).exp() * relative_exponential(h / 2) - atomic
    check += sum(
        c * (-a * (L - length)).exp() * relative_exponential(-a * h)
        for c, a in zip(shifted, slopes, strict=True)
    )
    need(check.overlaps(linear), "strip cross average")
    norm = quadratic / (S * length)
    compression = linear**2 / (S * length)
    z = (-h / 2).exp()
    energy = (
        (arb(1) / 4).digamma()
        - arb.pi().log()
        + (1 + z).log()
        - (-(-h / 2).expm1()).log()
    )
    energy += 2 * z.atan() + h - 2 * (h / 2).sinh()
    margin = energy - 2 * h * norm
    need(
        energy > 0 and margin > S / 2 > arb(1) / 32 and norm > 0 and compression > 0,
        "strip reserve",
    )
    need(norm > compression if size else norm.overlaps(compression), "weighted Cauchy")
    return dict(
        start_hundredths=start,
        increment_hundredths=size if size else None,
        original_step=not size,
        active_panels=active,
        retained_terms=n,
        mean_over_sqrt_h=box(linear / length.sqrt()),
        norm_over_h=box(norm),
        compressed_over_h=box(compression),
        strip_floor=box(energy),
        remaining_strip=box(margin),
        older_rectangle_only=True,
    )


def audit():
    need(sys.version_info[:2] == (3, 12) and flint.__version__ == "0.9.0", "runtime")
    with ctx.workprec(BITS):
        ell = arb(161) / 100
        H = 16 * (ell / 4).sinh() ** 2 / ell
        S = diagonal(ell, H)
        table = bases(LIMIT)
        trials = [
            strip(ell, S, table, L, h)
            for L, h in ((338, 4), (338, 6), (342, 2), (338, 0), (342, 0), (344, 0))
        ]
        evidence = dict(
            length="161/100",
            bits=BITS,
            grid=GRID,
            diagonal=box(S),
            arithmetic_cutoff=LAST,
            sieve_limit=LIMIT,
            subexponential_bound_proved=False,
            eventual_prime_sign_proved=False,
            arbitrary_windows_certified=False,
            RH_certified=False,
            xi=xi_filter(ell),
            remote=remote_constants(),
            strip_probes=trials,
            **sweep(table, ell, H, S),
        )
        validate(evidence)
        return evidence


def validate(d):
    """Rational relationships. The runner separately compares every byte."""

    def check(test, msg):
        if not test:
            raise ValueError(msg)

    def q(a):
        n, k = a
        check(str(int(n)) == n and k in (-GRID, -256, 0), "dyadic")
        return int(n) * Q(2) ** k

    def iv(v):
        a, b = q(v["lo"]), q(v["hi"])
        check(a == b == 0 or b - a == Q(2) ** -GRID, "invalid enclosure")
        return a, b

    def within(v, lo, hi):
        a, b = iv(v)
        check(Q(lo) < a <= b < Q(hi), "range")
        return a, b

    check(
        (d["length"], d["bits"], d["grid"], d["arithmetic_cutoff"], d["sieve_limit"])
        == ("161/100", BITS, GRID, LAST, LIMIT)
        and all(
            d[k] is False
            for k in (
                "subexponential_bound_proved",
                "eventual_prime_sign_proved",
                "arbitrary_windows_certified",
                "RH_certified",
            )
        ),
        "scope",
    )
    sl, sh = within(d["diagonal"], ".08315552", ".08315553")
    z = d["xi"]
    a, b = map(q, z["bracket"])
    l, h = within(z["zero"], 14, 15)
    check(
        l <= a < b <= h
        and b - a == Q(2) ** -256
        and z["sign_left"] * z["sign_right"] == -1,
        "isolating bracket",
    )
    dl, dh = within(z["derivative"], ".00138", ".00139")
    kl, kh = within(z["K"], ".01069", ".01070")
    ml, mh = within(z["mass"], ".497", ".498")
    bl, bh = within(z["linear_lower"], ".00002976", ".00002977")
    within(z["primitive_factor"], ".48", ".49")
    check(bl * ml <= dh * kh and bh * mh >= dl * kl, "linear lower")
    r = d["remote"]
    check(
        (
            r["old_length"],
            r["old_floor_bits"],
            r["increment_exponent_offset"],
            r["energy_split"],
            r["restricted_floor_bits"],
        )
        == ("169/50", 536, 490, 40, 537)
        and r["gap_included"] is False,
        "disconnected support",
    )
    for k, lim in [
        ("chebyshev", 13),
        ("kernel", "1.6"),
        ("norm_factor", 20),
        ("log_semigroup", 103),
        ("pointwise_ratio", 40),
        ("low_cost", ".001"),
    ]:
        within(r[k], 0, lim)
    rows = d["values"]
    check(len(rows) == LAST - 1, "row count")
    prev = [Q(0)] * 7
    for t, r in enumerate(rows, 2):
        check(
            r["T"] == t
            and r["nodes"] > prev[0]
            and 0 < r["D_positive"] <= r["positive"] <= r["nodes"],
            "knot counts",
        )
        l, u = iv(r["A"])
        wl, wh = iv(r["weight"])
        il, ih = iv(r["midpoint"])
        check(
            Q(t) - 1 < il < ih < Q(t) + 1
            and Q("1.64") < il - wh <= ih - wl < Q("1.65")
            and l > prev[1]
            and wl > prev[2],
            "weights or totals",
        )
        totals = []
        for i, sign in enumerate(("plus", "minus")):
            x, y = iv(r["D_" + sign])
            a, b = iv(r["cost_" + sign])
            check(
                x >= prev[3 + 2 * i] and a >= prev[4 + 2 * i] and x * x <= wh * b * sh,
                "weighted cost",
            )
            check((y < l if i == 0 else (y == b == 0) == (t == 2)), "node signs")
            totals.extend([x, a])
        prev = [r["nodes"], l, wl, *totals]
    check(
        (rows[-1]["nodes"], rows[-1]["positive"], rows[-1]["D_positive"])
        == (1106337, 475911, 475906),
        "last counts",
    )
    within(rows[-1]["A"], ".14594576048", ".14594576050")
    c = d["continuation"]
    check(
        (c["start"], c["end"], c["panels"], c["dimension"]) == (10, LAST, 1327825, 2)
        and c["full_window"] is False,
        "pair scope",
    )
    l, h = within(c["lower"], "-.04432", "-.04431")
    i, j = within(c["upper"], ".03799", ".03800")
    within(c["j_tail"], 0, ".00000000008")
    a, b = within(c["floor"], ".0388372", ".0388373")
    check(a <= sh - max(-h, i) and b >= sl - max(-l, j), "pair floor")
    c = d["prime_centers"]
    check(
        (c["stop"], c["count"], c["argmin"]) == (LAST, 234852, 1863509)
        and Q(".82076512") < q(c["continuous_lower"]) <= iv(c["minimum"])[0],
        "prime-only sweep",
    )
    probes = d["strip_probes"]
    check(len(probes) == 6, "strip probes")
    standard = [7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 29]
    for row, (L, h) in zip(
        probes,
        ((338, 4), (338, 6), (342, 2), (338, 0), (342, 0), (344, 0)),
        strict=True,
    ):
        check(
            (
                row["start_hundredths"],
                row["increment_hundredths"],
                row["retained_terms"],
            )
            == (L, h or None, 56)
            and row["original_step"] is (h == 0)
            and row["older_rectangle_only"] is True,
            "strip width",
        )
        expected = (
            [standard]
            if L + h < 344
            else [standard, standard + [31]] if L < 344 else [standard + [31]]
        )
        check(row["active_panels"] == expected, "strip contacts")
        a, b = iv(row["strip_floor"])
        l, u = iv(row["remaining_strip"])
        x, y = iv(row["mean_over_sqrt_h"])
        v, w = iv(row["norm_over_h"])
        k, m = iv(row["compressed_over_h"])
        check(
            y < 0
            and l > sh / 2
            and a > 0
            and l <= b
            and v > 0
            and k > 0
            and x * x >= k * sl
            and y * y <= m * sh,
            "strip orientation and denominator",
        )
        if h:
            check(
                v > m and l <= b - Q(h, 50) * v and u >= a - Q(h, 50) * w,
                "strip charge",
            )
        else:
            check(v <= m and w >= k and l <= b and u >= a, "tiny strip")


if __name__ == "__main__":
    import json

    print(json.dumps(audit(), indent=2, sort_keys=True))
