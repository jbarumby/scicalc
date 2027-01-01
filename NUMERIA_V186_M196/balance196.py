"""Optimize the single mixed-error payment on a fixed certified witness."""

from fractions import Fraction as Q
from records195 import up, down, check, interval, dyadic


def tune(source):
    check(
        source["tag"] == "172"
        and source["parity"] == 0
        and source["profile"] == "base",
        "source",
    )
    c = source["certificate"]
    check(c["status"] == "negative_minorant" and c["index"] == 0, "obstruction")
    v = list(map(int, c["vector"]))
    x = Q(sum(z * z for z in v[: source["cut"]]), sum(z * z for z in v))
    s = down(source["refinement"]["reserve"])
    eps, rho = [up(source["accounting"][k]) for k in ("eps", "rho")]
    check(0 < x < 1 and s == Q(2) ** -49, "weights")

    def change(j):
        t = Q(2) ** -j
        return 2 * (s - t) * (1 - x) - x * (eps + rho) ** 2 * (1 / t - 1 / s)

    best = max(range(31, 80), key=change)
    check(
        best == 54 and change(best) > max(change(best - 1), change(best + 1)),
        "best dyadic reserve",
    )
    lo, hi = interval(c["rayleigh"])
    check(
        hi + change(50) < 0 < lo + change(51) and lo + change(best) > Q(64, 10**158),
        "witness improvement",
    )
    return dict(
        exponent=best,
        gain=str(change(best)),
        witness_lower=str(lo + change(best)),
        witness_upper=str(hi + change(best)),
        first_positive_exponent=51,
        low_squared_fraction=str(1 - x),
        coupled_gain_inferred=False,
    )
