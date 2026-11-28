"""Lower bound for the high-mode compression of the exact Weil form."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

from flint import arb, ctx

from .assembly import PRIMES, T, WIDTH
from .edge_direction import band_tail_concentration_upper
from .transfer import WIDTH_CAP, ball, dyadic, pole_audit


PRIME_OPERATOR_CAP = Fraction(22, 5)


def prime_row_bound(width, cap=PRIME_OPERATOR_CAP):
    """Check weighted Schur on the exact spatial translations."""
    a, cap = ball(width), ball(cap)
    if not (arb(16).log() < 2 * a < arb(17).log()):
        raise ValueError("the support must include precisely the prime powers through 16")
    shifts = []
    cuts = [-a, a]
    for q, p in (*PRIMES, (16, 2)):
        offset, weight = arb(q).log(), arb(p).log() / arb(q).sqrt()
        shifts.extend(((offset, weight), (-offset, weight)))
        cuts.extend((a - offset, offset - a))
    cuts.sort(key=lambda x: x.mid())

    w = 1 / (2 * a**2)
    minima = []
    for left, right in zip(cuts, cuts[1:]):
        if not left < right:
            raise ArithmeticError("unable to order the translation boundaries")
        mid = (left + right) / 2
        active = []
        for offset, weight in shifts:
            location = mid + offset
            if -a < location < a:
                active.append((offset, weight))
            elif not (location < -a or location > a):
                raise ArithmeticError("unable to classify a translation on this interval")

        # Check cap*(1+w*x^2) - sum_j weight_j*(1+w*(x+offset_j)^2).
        quadratic = w * (cap - sum((weight for _, weight in active), arb(0)))
        linear = -2 * w * sum((weight * offset for offset, weight in active), arb(0))
        constant = cap - sum((weight * (1 + w * offset**2)
                              for offset, weight in active), arb(0))
        points = [left, right]
        if quadratic > 0:
            vertex = -linear / (2 * quadratic)
            if not (vertex < left or vertex > right):
                points.append(vertex)
        elif not quadratic <= 0:
            raise ArithmeticError("unable to certify the sign of the row quadratic")
        slack = min(((quadratic * x + linear) * x + constant).lower() for x in points)
        if not slack > 0:
            raise ArithmeticError("prime row cap did not close")
        minima.append(slack)
    return len(minima), min(minima)


def certify(modes=600, cut_frequency=820, bits=512):
    if type(modes) is not int or modes < 1:
        raise ValueError("the number of modes per parity must be positive")
    if type(cut_frequency) is not int or not 0 < cut_frequency <= T:
        raise ValueError("the frequency cutoff must be an integer in (0, T]")
    if type(bits) is not int or bits < 384:
        raise ValueError("use at least 384 bits to resolve the prime-16 strip")
    with ctx.workprec(bits):
        cells, slack = prime_row_bound(WIDTH)
        a, width_cap = ball(WIDTH), ball(WIDTH_CAP)
        if not (a < width_cap and 2 * width_cap * width_cap.exp() < 15
                and 2 * width_cap.sinh() < 9):
            raise ArithmeticError("the inherited factorial pole bounds do not apply")

        # Re psi(1/4+it/2) is nondecreasing for t>=0 by its termwise real series.
        arch_global = ((arb(1) / 4).digamma() - arb.pi().log()).lower()
        t = arb(cut_frequency)
        # Real Binet correction bounded by 1/(3t); its elementary term is
        # bounded by 2/t^2. The resulting lower bound increases with t.
        arch_far = ((t / (2 * arb.pi())).log() - 2 / t**2 - 1 / (3 * t)).lower()
        if not arch_far > arch_global:
            raise ArithmeticError("the far archimedean floor must exceed the global floor")
        pole = ball(pole_audit(modes)[1]).upper()
        rows = []
        for parity in (0, 1):
            concentration = band_tail_concentration_upper(modes, parity, 0, cut_frequency)
            # The pole contribution is positive semidefinite in the even sector.
            pole_loss = pole if parity else arb(0)
            lower = (arch_far - (arch_far - arch_global) * concentration
                     - ball(PRIME_OPERATOR_CAP) - pole_loss).lower()
            rows.append({
                "parity": parity,
                "low_frequency_concentration_upper_dyadic": dyadic(concentration),
                "pole_loss_upper_dyadic": dyadic(pole_loss),
                "exact_weil_tail_lower_dyadic": dyadic(lower),
                "tail_positive": bool(lower > 0),
            })
        return {
            "schema": "NUMERIA.P93V40.ACTUAL_TAIL.1",
            "scope": "exact Weil form restricted to the Legendre tail; head-tail cross open",
            "width_exact": str(WIDTH),
            "excluded_modes_per_parity": modes,
            "cut_frequency": cut_frequency,
            "precision_bits": bits,
            "weight": "1+x^2/(2*a^2)",
            "spatial_prime_operator_cap_exact": str(PRIME_OPERATOR_CAP),
            "prime_powers": [q for q, _ in (*PRIMES, (16, 2))],
            "spatial_cells_checked": cells,
            "minimum_spatial_weighted_row_slack_lower_dyadic": dyadic(slack),
            "archimedean_global_lower_dyadic": dyadic(arch_global),
            "archimedean_far_lower_dyadic": dyadic(arch_far),
            "sectors": rows,
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--modes", type=int, default=600)
    parser.add_argument("--cut-frequency", type=int, default=820)
    parser.add_argument("--bits", type=int, default=512)
    io = parser.add_mutually_exclusive_group(required=True)
    io.add_argument("--verify", type=Path)
    io.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.verify:
        expected = json.loads(args.verify.read_text())
        if expected["schema"] != "NUMERIA.P93V40.ACTUAL_TAIL.1":
            raise ValueError("unexpected exact Weil tail certificate schema")
        actual = certify(expected["excluded_modes_per_parity"], expected["cut_frequency"],
                         expected["precision_bits"])
        if actual != expected:
            raise ValueError("the directed tail replay differs from the certificate")
        print(f"Verified {args.verify}")
    else:
        report = certify(args.modes, args.cut_frequency, args.bits)
        args.out.write_text(json.dumps(report, indent=2) + "\n")
        print([row["tail_positive"] for row in report["sectors"]])


if __name__ == "__main__":
    main()
