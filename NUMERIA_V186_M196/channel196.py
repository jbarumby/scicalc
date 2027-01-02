"""Rebuild the S37 reserve and certify the GL144 channel on E600."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import sys

from flint import arb, arb_mat, ctx

import reserve196 as reserve
from reserve196 import need

CUTS = (4250, *range(4256, 4500, 16), 4500)
WEIGHT = F(1, 512)


def gram(p, width):
    from certify import ball

    need(
        p in (0, 1) and width == reserve.historical().WIDTHS["S37"], "channel geometry"
    )
    with ctx.workprec(1024):
        a = ball(width)
        roots = [arb.legendre_p_root(144, j, weight=True) for j in range(144)]
        need(
            all(-1 < x < 1 and w > 0 for x, w in roots)
            and sum(w for _, w in roots).contains(2),
            "Gauss rule",
        )
        G = arb_mat(600, 600)
        scale = [
            ((-1) ** j) * (a * (2 * (2 * j + p) + 1) / arb.pi()).sqrt()
            for j in range(600)
        ]
        for l, r in zip(CUTS, CUTS[1:]):
            A = arb_mat(144, 600)
            for i, (x, w) in enumerate(roots):
                z = a * (l + r + (r - l) * x) / 2
                s, c = z.sin_cos()
                j0 = s / z
                j1 = (j0 - c) / z
                factor = ((r - l) * w).sqrt()
                A[i, 0] = scale[0] * factor * (j1 if p else j0)
                for j in range(1, 600):
                    j0 = j1 * (4 * j - 1) / z - j0
                    j1 = j0 * (4 * j + 1) / z - j1
                    A[i, j] = scale[j] * factor * (j1 if p else j0)
                if i == 0:
                    for j in (0, 1, 599):
                        m = 2 * j + p
                        direct = (
                            z.bessel_j(m + arb(1) / 2)
                            * (a * (2 * m + 1) * (r - l) * w / (2 * z)).sqrt()
                        )
                        need(
                            direct.rel_accuracy_bits() > 500
                            and A[i, j].overlaps((-1) ** j * direct),
                            "Bessel sign or normalization",
                        )
            with ctx.workprec(640):
                G += A.transpose() * A
            print("GL144", p, l, r, flush=True)
        return G


def header(p, base):
    reserve.verify(base, p)
    return dict(
        stage="M196-S37-GL144",
        parity=p,
        status="certified_positive",
        reserve_sha256=sha256(reserve.historical().encoded(base)).hexdigest(),
        band=list(CUTS),
        nodes=2448,
        columns=600,
        bessel_checks=51,
        bits=[1024, 640, 1536],
        head_weight=str(WEIGHT),
        **dict.fromkeys(reserve.FLAGS, False),
    )


def verify(record, p, base=None):
    v = reserve.historical()
    if base is None:
        base = v.load(
            (reserve.HERE / "certificates" / f"reserve-{p}.json").read_bytes()
        )
    expected = header(p, base)
    need(
        set(record) == set(expected) | {"certificate"}
        and v.encoded({k: record[k] for k in expected}) == v.encoded(expected),
        "channel metadata",
    )
    v.check_positive(
        record["certificate"], "S37", p, 600, v.down(base["accounting"]["reserve"])
    )
    need(
        record["certificate"]["factor_digest"] != base["certificate"]["factor_digest"],
        "unchanged Gram",
    )


def produce(p):
    import produce as m193

    captured = []
    original = m193.gram_test

    def keep(N, delta):
        captured.append((N, delta))
        return original(N, delta)

    try:
        m193.gram_test = keep
        base = reserve.produce(p)
    finally:
        m193.gram_test = original
    ((N, delta),) = captured
    G = gram(p, F(base["head"]["width"]))
    with ctx.workprec(1536):
        weight = arb(WEIGHT.numerator) / WEIGHT.denominator
        need(weight.is_exact(), "channel coefficient")
        cert = original(N - G * weight, delta)
    record = dict(**header(p, base), certificate=cert)
    verify(record, p, base)
    return record, base


def summary(root):
    v = reserve.historical()
    out = []
    for p in (0, 1):
        directory = Path(root) / "certificates"
        raw = (directory / f"channel-{p}.json").read_bytes()
        record = v.load(raw)
        base = (directory / f"reserve-{p}.json").read_bytes()
        need(
            v.encoded(record) == raw
            and record["reserve_sha256"] == sha256(base).hexdigest(),
            "channel binding",
        )
        verify(record, p, v.load(base))
        c = record["certificate"]
        out.append(
            dict(
                parity=p,
                status=record["status"],
                sha256=sha256(raw).hexdigest(),
                head_weight=str(WEIGHT),
                gram_error_upper=c["gram_error"]["dyadic"],
                physical_floor=c["physical_floor"]["dyadic"],
            )
        )
    return out


if __name__ == "__main__":
    sector, dest, *extra = sys.argv[1:]
    need(len(extra) <= 1, "optional reserve destination")
    obj, base = produce(int(sector))
    for file, record in zip([dest, *extra], (obj, base)):
        with Path(file).open("xb") as f:
            f.write(reserve.historical().encoded(record))
