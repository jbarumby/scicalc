"""Directed constants for RESOLVENT.md and UNIFORM_EXTENSION.md.

This module checks analytic implications only. It does not read matrices
or supply the premise of a positive floor in an individual window.
"""

import json
import sys

import flint
from flint import arb, ctx


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def endpoint(x, *, upper=True):
    with ctx.workprec(96):
        y = x.upper() if upper else x.lower()
        require(y.is_finite() and y.is_exact(), "finite endpoint")
        require(y >= x if upper else y <= x, "directed endpoint")
        m, e = y.man_exp()
        return [str(m), int(e)]


def shifts(B):
    require(29 < B.exp() < 30, "maximum prime power")
    powers = {}
    for p in range(2, 30):
        if any(p % k == 0 for k in range(2, p)):
            continue
        q = p
        while q < 30:
            require(q not in powers, "duplicate prime power")
            powers[q] = p
            q *= p
    require(len(powers) == 16 and powers[29] == 29, "support")
    signed = []
    for q, p in sorted(powers.items()):
        d = arb(q).log()
        w = arb(p).log() / arb(q).sqrt()
        signed.extend([(-d, w), (d, w)])
    return signed


def rows(B, a, D, signed, cells):
    """Cover the whole interval. Keep uncertain contacts on the upper side."""

    def weight(x):
        return (arb(13) + 7 * (2 * x / B - 1) ** 2) / 20

    require(
        arb(14) / (5 * B) < 1 and (a + a**2) < 2 * a * 13 / 20,
        "small jump weight commutator",
    )
    one, two, lower = arb(0), arb(0), arb(100)
    for i in range(cells):
        x, y = B * i / cells, B * (i + 1) / cells
        s, s2, t = arb(0), arb(0), arb(0)
        for d, w in signed:
            if y + d < 0 or x + d > B:
                continue
            s += w
            s2 += w**2
            t += w * max(weight(x + d).upper(), weight(y + d).upper())
        z = weight(y if 2 * i < cells else x)
        lower = min(lower, ((D - 2 * a) * z - t).lower())
        one = max(one, s.upper())
        two = max(two, s2.upper())
    require(
        one < arb(8321) / 1000 and two < arb(497) / 100 and lower > arb(142) / 100,
        "weighted translation rows",
    )
    return one, two, lower


def local_checks(log2):
    """Full low-energy norms at h=exp(-48*(L+1)^2), not point samples."""
    cases = []
    for start, S in ((322, 607), (330, 630), (336, 648), (338, 654)):
        D = arb(start) / 100 + 1
        x = 48 * D**2
        h = (-x).exp()
        low = (45 * (8 * (1 + x)).sqrt() + 600) ** 2 * h
        full = arb((1, 86)) * h * (28 + x / 2) ** 2
        ratio = low * arb((1, 2 * S)) / (2 * D**2)
        high_ratio = full * arb((1, 14)) / (2 * D**2)
        weighted = full * arb((1, 1100)) / (4 * D**2)
        require(
            x > 850
            and 0 < h < arb((1, -500))
            and 0 < ratio < 1
            and 0 < high_ratio < 1
            and 0 < weighted < 1
            and S * log2 > 0,
            "local spectral and resolvent bounds",
        )
        cases.append(
            dict(
                start_hundredths=start,
                required_floor_bits_at_most=S,
                small_t_ratio_upper=endpoint(ratio),
                large_t_ratio_upper=endpoint(high_ratio),
                weighted_ratio_at_1100_upper=endpoint(weighted),
            )
        )
    return cases


def audit():
    require(sys.version_info[:2] == (3, 12) and flint.__version__ == "0.9.0", "runtime")
    with ctx.workprec(320):
        B = arb(339) / 100
        a = arb((1, -15))
        r = arb((1, -7))
        cells = 4096
        log2 = arb(2).log()
        alpha = (arb(1) / 4).digamma() - arb.pi().log()
        t = (-a / 2).exp()
        D = alpha + 2 * t.atanh() + 2 * t.atan() - r
        beta = 2 * a + (1 + a) / (2 * D)
        require(
            -6 < alpha < 0 and arb(796) / 100 < D < 8 and beta < arb(64) / 1000,
            "edge barrier",
        )

        signed = shifts(B)
        sigma, squares, slack = rows(B, a, D, signed, cells)
        pair = arb(0)
        for i, (d, w) in enumerate(signed):
            for j, (e, v) in enumerate(signed):
                if i == j:
                    continue
                gap = abs(d - e)
                require(gap > arb(1) / 29, "shift separation")
                if not gap > arb(1) / 2:
                    pair += 2 * w * v / gap
        require(pair < 349, "close pairs")
        n2 = 4 * (B + B.sinh())
        remainder = n2 + 1 / (2 * a)
        mass = (1 / (4 * a)).log()
        off = n2 + 4 * (B / 2).cosh() * mass
        shifted = squares * remainder + sigma**2 * off + pair * mass
        require(
            remainder < 129**2 and shifted < 313**2, "single and translated kernels"
        )
        K = (arb(129) + 313 / (arb(142) / 100)) / (arb(796) / 100 - arb(64) / 1000)
        require(K < 45 and 129 + 45 * (sigma + a + arb(1) / 2) < 600, "projected bound")

        # Full spectral projection used to initialize the weighted comparison.
        full_shift = sum(w for _, w in signed) / 2
        pole = 4 * (B / 2).sinh()
        total = 2 * (full_shift + pole)
        heat_time = arb(9) / 16
        heat = (2 * heat_time * (1 + 6 + 45)).exp() * 9 / (2 * arb.pi())
        require(
            total < 45 and B + full_shift + pole + B.log() / 2 < 27 and heat < 2**86,
            "semigroup",
        )
        h = arb((1, -500))
        c = (
            arb.pi() / 2
            + (B * h).sqrt() * (1 + 2 * (B / 2).cosh())
            + (sum(w**2 for _, w in signed) / 2).sqrt()
        )
        require(h < arb(1) / 29 < log2 and c < 4, "strip norm")

        x0 = arb((1, 22))
        reserve = 7 + 2 * 4**2 / r + 1
        loss = (45 * (8 * (1 + x0)).sqrt() + 600) ** 2 / (x0 - reserve)
        require(reserve == 4104 and x0 > 500 * log2 and loss < 2**14, "width modulus")
        require(
            arb(161) / 50 + arb((1, -483)) < B and arb(338) / 100 + arb((1, -483)) < B,
            "room for adjacent extension",
        )

        # Independent identities behind the spectral test and upper envelope.
        require(
            22 * (arb(422) / 100) ** 2 - 7 > 1
            and (arb(422) / 100) ** 2 > 8
            and arb(8) / 21 < arb(1) / 2,
            "two energy bands",
        )
        require(
            2 * log2 / (8 * arb(1).exp()) > arb(1) / 32 and (2 * arb.pi()).log() > 0,
            "test space asymptotic coefficients",
        )
        return dict(
            bits=320,
            projection_condition_globally_refuted=True,
            weighted_uniform_proved=False,
            arbitrary_windows_certified=False,
            lower_width="161/50",
            upper_width="339/100",
            input_width_at_most="169/50",
            lipschitz_bits=14,
            half_width_extra_bits=16,
            floor_loss_bits=1,
            first_S=484,
            grid_cells=cells,
            signed_shifts=len(signed),
            barrier_D_lower=endpoint(D, upper=False),
            barrier_D_upper=endpoint(D),
            barrier_loss_upper=endpoint(beta),
            row_mass_upper=endpoint(sigma),
            row_squares_upper=endpoint(squares),
            row_slack_lower=endpoint(slack, upper=False),
            close_pair_upper=endpoint(pair),
            kernel_upper=endpoint(remainder.sqrt()),
            translated_kernel_upper=endpoint(shifted.sqrt()),
            pointwise_factor_upper=endpoint(K),
            semigroup_norm_squared_upper=endpoint(heat),
            strip_norm_upper=endpoint(c),
            increment_cost_upper=endpoint(loss),
            conditional_spectral_checks=local_checks(log2),
            weighted_floor_bits_at_most=1100,
        )


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2, sort_keys=True))
