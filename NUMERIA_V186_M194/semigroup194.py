"""Directed checks for the local implication in SEMIGROUP.md."""

from flint import arb, ctx


def _require(ok, name):
    if not ok:
        raise ArithmeticError(name)


def _endpoint(x, upper=True):
    with ctx.workprec(96):
        y = x.upper() if upper else x.lower()
        _require(y.is_finite() and y.is_exact(), "dyadic bound")
        _require(y >= x if upper else y <= x, "outward rounding")
        m, e = y.man_exp()
        return [str(m), int(e)]


def check():
    """Check every input exponent, independently of any matrix result."""
    first, last, extra = 432, 484, 102
    # Resolve 1-exp(-h/2) even for the shortest strip.
    with ctx.workprec(896):
        pi, log2 = arb.pi(), arb(2).log()
        end = arb(331) / 100
        maxh = arb((1, -first - extra))
        alpha = (arb(1) / 4).digamma() - pi.log()
        _require(
            arb(33) / 10 + maxh < end
            and maxh < arb(1) / 27 < log2
            and 27 < end.exp() < 28
            and -6 < alpha < 0,
            "window and support",
        )
        # Prime powers up to 27, counted by their unique prime base.
        powers = []
        for p in range(2, 28):
            if all(p % k for k in range(2, p)):
                q = p
                while q < 28:
                    powers.append(q)
                    q *= p
        _require(len(powers) == len(set(powers)) == 15, "prime powers")
        weight = arb(3) / 4
        pole = 4 * (end / 2).sinh()
        _require(2 / arb(1).exp() < weight and pole < 11, "kernel masses")
        shifts = len(powers) * weight
        mass = 2 * (shifts + pole)
        kernel = end + shifts + pole + end.log() / 2
        c2 = (
            pi / 2
            + (end * maxh).sqrt() * (1 + 2 * (end / 2).cosh())
            + arb(len(powers)).sqrt() * weight
        )
        _require(mass < 45 and kernel < 27 and c2 < 5, "operator constants")
        t = arb(9) / 16
        heat = (1 + 1 / (2 * t - 1)) / (2 * pi)
        projection = (2 * t * (1 + 6 + 45)).exp() * heat
        _require(projection < 2**86, "projection bound")
        lows, floors = [], []
        for S in range(first, last + 1):
            n = S + extra
            h = arb((1, -n))
            x = (-h / 2).exp()
            diagonal = alpha + 2 * x.atanh() + 2 * x.atan() + h - 2 * (h / 2).sinh()
            d = n * log2 - 7
            _require(0 < h <= maxh and diagonal > d > 350, "strip diagonal")
            b = arb((1, S + 86)) * h * (28 + n * log2 / 2) ** 2
            floor = d - 2 * (1 + 5**2)
            _require(0 < b < 1 and floor > 298, "Schur and Young")
            lows.append(b.upper())
            floors.append(floor.lower())
        return dict(
            first_S=first,
            last_S=last,
            checked=len(floors),
            full_width_extra_bits=extra,
            half_width_extra_bits=extra + 1,
            floor_loss_bits=1,
            mass_upper=_endpoint(mass),
            projection_squared_upper=_endpoint(projection),
            kernel_upper=_endpoint(kernel),
            c2_upper=_endpoint(c2),
            b_low_upper=_endpoint(max(lows)),
            strip_floor_lower=_endpoint(min(floors), upper=False),
            uniform_hypothesis_proved=False,
        )


if __name__ == "__main__":
    import json

    print(json.dumps(check(), sort_keys=True, indent=2))
