"""Integer supersolution for the regularized resolvent and directed strip constants."""

from math import isqrt
from hashlib import sha256
from flint import arb, ctx
import contact196
from uniform195 import endpoint, require
from fractions import Fraction as Q

S = 2**24
P = 2**12


def floor(x):
    return int(x.lower().floor().unique_fmpz())


def ceil(x):
    return int(x.upper().ceil().unique_fmpz())


def updiv(a, b):
    return (a + b - 1) // b


def iterate(N, rise, shifts, D, a, B, R2, off, close):
    moves = []
    for d, w in shifts:
        q = d * N / B
        j = floor(q)
        require(j < q < j + 1, "shift cell")
        moves.append((j, ceil(w * S)))
    D0 = floor(D * S)
    lip = rise * N / (B * P)
    cost = ceil(lip * (a / 2 + a * a) * P * S)
    diag = ceil(R2)
    off = ceil(off)
    cross = ceil(close)
    charge = []
    for i in range(N + 1):
        row = [w for j, w in moves if -1 <= i + j <= N]
        b = diag * sum(w * w for w in row) + off * sum(row) ** 2 + cross * S * S
        charge.append(cost + P * (isqrt(b) + 1))
    weights = [0] * (N + 1)
    for k in range(96):
        ext = [0] * (N + 3) + weights + [0] * (N + 3)
        mx = [
            max(v0, v1, v2, v3)
            for v0, v1, v2, v3 in zip(ext, ext[1:], ext[2:], ext[3:])
        ]
        # i+j-1 ... i+j+2, restricted to shifted old intervals
        nxt = charge[:]
        for j, w in moves:
            for i in range(max(0, -1 - j), min(N + 1, N + 1 - j)):
                nxt[i] += w * mx[N + 2 + i + j]
        nxt = [updiv(x, D0) for x in nxt]
        for i in range(1, N + 1):
            nxt[i] = max(nxt[i], nxt[i - 1] - rise)
        for i in range(N - 1, -1, -1):
            nxt[i] = max(nxt[i], nxt[i + 1] - rise)
        if nxt == weights:
            break
        weights = nxt
    else:
        raise ArithmeticError("fixed point")
    # Re-check the final weights without iteration or an interpolant.
    require(
        min(weights) > 0
        and all(abs(u - v) <= rise for u, v in zip(weights, weights[1:])),
        "slope",
    )
    for i, z in enumerate(weights):
        load = 0
        for j, w in moves:
            l = i + j
            if -1 <= l <= N:
                load += w * max(weights[max(0, l - 1) : min(l + 3, N + 1)])
        require(D0 * z >= load + charge[i] and 2 * charge[i] >= S * z, "supersolution")
    return (
        k + 1,
        Q(max(weights), P),
        Q(min(weights), P),
        sha256(" ".join(map(str, weights)).encode()).hexdigest(),
    )


def audit():
    with ctx.workprec(320):
        B = arb(345) / 100
        a = arb((1, -13))
        alpha = (arb(1) / 4).digamma() - arb.pi().log()
        t = (-a / 2).exp()
        D = alpha - arb((1, -8)) + 1 + 2 * t.atanh() + 2 * t.atan()
        terms = contact196.active(contact196.WIDTHS["172"])
        shifts = [
            (s * arb(q).log(), arb(r).log() / arb(q).sqrt())
            for q, r in terms
            for s in (-1, 1)
        ]
        m = 1 + (1 / (4 * a)).log()
        n2 = 4 * (B + B.sinh())
        R2 = n2 + 1 / a
        off = n2 + 4 * (B / 2).cosh() * m
        require(
            all(
                abs(d - e) > 1 / arb(32)
                for i, (d, w) in enumerate(shifts)
                for e, v in shifts[:i]
            ),
            "shift separation",
        )
        close = sum(
            2 * w * v / abs(d - e)
            for d, w in shifts
            for e, v in shifts
            if d != e and not abs(d - e) > arb(1) / 2
        )
        require(31 < B.exp() < 32 and len(terms) == 17, "power range")
        cells = 8192
        rise = 6144
        rounds, mx, mn, digest = iterate(
            cells, rise, shifts, D, a, B, R2, off, close * m
        )
        require(72 < mn < mx < 165 and 7 < D < 8 and R2 < 91**2, "spatial constants")
        d = D - arb(1) / 2
        loss = 2 * a + (1 + a) / (2 * d)
        require(33 * (d - loss) > 165 + 65 + (16 / D) * (arb(1) / 4 + a / 2), "barrier")
        require(
            n2 + 1 / (2 * a) < 65**2
            and 1 / (4 * a) < 2 * 65 * 16
            and 33 * d.sqrt() < 88,
            "boundary slope",
        )
        mass = sum(w for _, w in shifts) / 2
        square = sum(w * w for _, w in shifts) / 2
        vmax = 33 + 32 / D
        smooth = B + 4 * (B / 2).sinh() + mass + (B / a).log() / 2
        require(
            vmax * smooth + arb(33) / 2 + 8 / D < 1200 and smooth < 30,
            "kernel remainder",
        )
        h = arb(-256).exp()
        require(h < 1 / arb(32) and arb(2).log() - h > arb(1) / 2, "separated outputs")
        c = (arb.pi() ** 2 / 4 + square).sqrt() + (B * h).sqrt() * (
            2 + 2 * (B / 2).cosh()
        )
        require(
            c < arb("2.8") and 2 * (D - alpha + arb((1, -8))) < 27, "frequency bound"
        )

        # Envelope for x times the direct transfer. |F(Cg)|<=sqrt(h)*(31+x/2).
        def costs(x):
            x = arb(x)
            high = arb("2.8") ** 2 / (1 - (4 * x.log() + 27) / x)
            low = 2 * (31 / x + arb(1) / 2) ** 2 / (arb.pi() * x)
            u = (-x / 2).exp() * (88 * (1 + x).sqrt() + 1200)
            return high + low, (20 * x).sqrt() * u, x * u * u

        basic, correction, _ = costs(256)
        main, mixed, small = costs(850)
        require(
            basic + correction < 10 and main + mixed + 2**600 * small < arb("8.4"),
            "direct estimates",
        )
        x = arb(2**24)
        loss_rate = (88 * (1 + x).sqrt() + 1200) ** 2 / (x - 8 - 10 / x)
        require(loss_rate < 7800 and 48 * (arb(422) / 100) ** 2 > 850, "strip budget")
        return dict(
            bits=320,
            cells=cells,
            rise=rise,
            rounds=rounds,
            max_weight=str(mx),
            min_weight=str(mn),
            weights_sha256=digest,
            source="345/100",
            D_lower=endpoint(D, upper=False),
            D_upper=endpoint(D),
            signed=len(shifts),
            square_upper=endpoint(square),
            max_shifted_mass_upper=endpoint(mass),
            R2_upper=endpoint(R2),
            off_upper=endpoint(off),
            pairs_upper=endpoint(close),
            singular_coefficient_upper=endpoint(33 * d.sqrt()),
            strip_norm_upper=endpoint(c),
            direct_regular_upper=endpoint(basic + correction),
            direct_at_850_upper=endpoint(main + mixed + 2**600 * small),
            width_loss_upper=endpoint(loss_rate),
            bound_floor_bits_at_most=600,
            lipschitz=7800,
            half_width_extra_bits=15,
            uniform_global_proved=False,
        )
