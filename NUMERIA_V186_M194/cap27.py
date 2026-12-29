"""Exact weighted spatial Schur test on fresh symmetric grids."""

from fractions import Fraction
from hashlib import sha256
from math import isqrt

from flint import arb, ctx

S = 2**48
W = 2**40
LEVELS = ((4096, 64), (16384, 24), (65536, 16), (262144, 12))


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def support(width):
    """Determine all active q=r**k for the two regions of this experiment."""
    require(isinstance(width, Fraction), "rational half-width")
    with ctx.workprec(512):
        length = 2 * arb(width.numerator) / width.denominator
        require(arb(25).log() < length < arb(29).log(), "support beyond experiment")
        active = []
        for r in range(2, 29):
            if any(r % d == 0 for d in range(2, isqrt(r) + 1)):
                continue
            q = r
            while q < 29:
                shift = arb(q).log()
                if shift < length:
                    active.append((q, r))
                else:
                    require(shift > length, "ambiguous endpoint")
                q *= r
        return tuple(sorted(active))


def thresholds(width, terms, cells):
    """Return the certified order of the 2*len(terms) fractional jumps."""
    require(
        terms == support(width),
        "missing, duplicated, misweighted or inactive prime powers",
    )
    require(type(cells) is int and cells >= 2, "grid size")
    records = []
    with ctx.workprec(512):
        length = 2 * arb(width.numerator) / width.denominator
        for q, r in terms:
            h = S * arb(r).log() / arb(q).sqrt()
            coeff = int(h.upper().ceil().unique_fmpz())
            require(0 < coeff and coeff - 1 < h < coeff, "directed ceiling")
            for sign in (-1, 1):
                offset = sign * cells * arb(q).log() / length
                left = int(offset.lower().floor().unique_fmpz())
                jump = left + 1 - offset
                require(0 < jump < 1 and -cells <= left < cells, "directed shift")
                records.append((jump, q, sign, left, coeff))
        records.sort(key=lambda t: t[0].mid())
        require(all(a[0] < b[0] for a, b in zip(records, records[1:])), "jump order")
    return [t[1:] for t in records]


def maxima(weights, records, half=False):
    """Use exact integer arithmetic to sweep all thresholds in each cell."""
    n = len(weights)
    padded = [0] * n + weights + [0] * n
    jumps = [(d, k) for _, _, d, k in records]
    result = []
    for i in range(n, n + (n // 2 if half else n)):
        total = sum(k * padded[i + d] for d, k in jumps)
        peak = total
        for d, k in jumps:
            j = i + d
            total += k * (padded[j + 1] - padded[j])
            if total > peak:
                peak = total
        result.append(peak)
    return result


def propose(width, terms, levels):
    """Propose weights only. The final cap is recomputed on every cell."""
    weights = [W]
    for n, rounds in levels:
        require(n % 2 == 0 and n % len(weights) == 0 and rounds > 0, "refinement")
        records = thresholds(width, terms, n)
        split = n // len(weights)
        weights = [w for w in weights for _ in range(split)]
        for _ in range(rounds):
            values = [
                x + S * weights[i]
                for i, x in enumerate(maxima(weights, records, half=True))
            ]
            scale = max(values)
            w = [(v * W + scale // 2) // scale for v in values]
            weights = w + w[::-1]
    return weights


def cap(width: Fraction, terms: tuple):
    """Certify the cap for the actual width and prime-power list."""
    terms = tuple(terms)
    weights = propose(width, terms, LEVELS)
    require(all(type(v) is int and v > 0 for v in weights), "positive weights")
    records = thresholds(width, terms, len(weights))
    rows = maxima(weights, records)
    bound = max(Fraction(x, S * v) for x, v in zip(rows, weights, strict=True))
    return bound, dict(
        cap=str(bound),
        cells=len(weights),
        levels=[list(k) for k in LEVELS],
        coefficient_scale=S,
        weight_scale=W,
        minimum_weight=min(weights),
        weights_sha256=sha256(" ".join(map(str, weights)).encode()).hexdigest(),
        ordered_jumps=[list(t) for t in records],
    )
