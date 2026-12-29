"""Independent analytic controls. No M194 matrix or result is read here."""

import sys
from flint import arb, ctx
from certify import need, ball, lower, upper
from assembly import box
from primitive194 import coefficients, K
from binetaudit import check_moment
from geometry194 import WIDTHS, active
from compute194 import BASE, FLAGS, write
import strip194, taylor194
import deficit194, semigroup194


def contact(width, q, r):
    a = ball(width)
    u = arb(q).log() / a
    weight = arb(r).log() / arb(q).sqrt()
    gap = 2 * a - arb(q).log()
    need(gap > 0 or gap < 0, "ambiguous contact")
    h = gap / a if gap > 0 else arb(0)
    return dict(
        q=q,
        prime=r,
        gap=box(gap),
        weight=box(weight),
        even=box(-weight * h),
        odd=box(weight * h * (3 * u * u - h * h) / 4),
    )


def strip_bounds():
    # Constants on [3.22, 3.30], allowing an extra strip of length at most 2^-1046.
    with ctx.workprec(384):
        log2 = arb(2).log()
        alpha = (arb(1) / 4).digamma() - arb.pi().log()
        end = arb(331) / 100
        weight = 2 / arb(1).exp()
        mass = 4 * (end / 2).sinh()
        maxh = arb((1, -1046))
        need(
            -6 < alpha < 0
            and 27 < end.exp() < 28
            and weight < arb(3) / 4
            and mass < 11,
            "strip support",
        )
        K = 30 * weight + mass
        c4 = arb.pi() / arb(2).sqrt() + end + 15 * weight + mass
        c2 = (
            arb.pi() / 2
            + (end * maxh).sqrt() * (1 + 2 * (end / 2).cosh())
            + 15 * weight
        )
        need(
            K < 34 and c4 < 32 and c2 < 14 and 161 * log2 > 8 * arb(41) / 3,
            "strip constants",
        )
        separate = []
        for percent in (2, 6, 8):
            h = arb(percent) / 100
            t = (-h / 2).exp()
            d = alpha + 2 * t.atanh() + 2 * t.atan() + h - 2 * (h / 2).sinh()
            need(0 < h < log2 and d > 0, "strip diagonal")
            separate.append(dict(hundredths=percent, lower=lower(d)))
        rules = []
        for S in (432, 448, 484):
            step = 2 * S + 182
            h = arb((1, -step))
            low = arb((1, S + 91)) * h.sqrt()
            floor = step * log2 - 7 - 2 * (low + c2 * c2)
            need(0 < h <= maxh and low == 1 and floor > 1, "propagated bound")
            rules.append(
                dict(
                    required_floor_bits=S,
                    half_width_increment_bits=step + 1,
                    output_floor_bits=S + 1,
                    new_strip_floor=lower(floor),
                )
            )
        return dict(
            K=upper(K),
            c2=upper(c2),
            c4=upper(c4),
            isolated=separate,
            implications=rules,
            uniform_hypothesis_proved=False,
        )


def audit():
    with ctx.workprec(768):
        coeff, c = coefficients(K)
        binet = dict(
            coefficients=list(map(str, coeff)),
            C=str(c),
            moments=[check_moment(j) for j in range(1, K + 3)],
        )
        crossings = {}
        for tag, width in WIDTHS.items():
            terms = active(width)
            samples = [contact(width, q, r) for q, r in ((25, 5), (27, 3), (29, 29))]
            need(
                all(
                    (s["q"], s["prime"]) in terms
                    for s in samples[: (1 if tag == "162" else 2)]
                ),
                "probe support",
            )
            crossings[tag] = samples
        threshold = box(arb(27).log() / 2)
    return dict(
        stage="M194",
        base_commit=BASE,
        threshold=threshold,
        crossings=crossings,
        binet=binet,
        rectangles=strip194.audit(),
        finite_deficit=deficit194.audit(),
        adjacent_strip=strip_bounds(),
        semigroup=semigroup194.check(),
        moments=taylor194.audit(),
        arbitrary_windows_certified=False,
        **dict.fromkeys(FLAGS, False)
    )


if __name__ == "__main__":
    write(audit(), sys.argv[1])
