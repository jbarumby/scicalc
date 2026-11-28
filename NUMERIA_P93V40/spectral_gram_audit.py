"""Check the exact-integer Gram error on a late quadrature panel of V.40."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

from flint import acb, arb, arb_mat, ctx

from .assembly import PRIMES, WIDTH, _ball, _bessels
from .certified_gram import enclosed_factor_gram
from .transfer import dyadic


def run():
    left, right, order = 3904, 3920, 120
    modes, start, precision, fraction_bits = 200, 600, 384, 48
    with ctx.workprec(precision):
        a, pi = _ball(WIDTH), arb.pi()
        weights = [(2 * arb(p).log() / arb(q).sqrt(), arb(q).log()) for q, p in PRIMES]
        norm = [(-1)**(n//2) * (2*a*(2*n+1)).sqrt()
                for n in range(2*start, 2*(start+modes))]
        factors = [[[], []], [[], []]]
        quarter, log_pi = arb(1)/4, pi.log()
        for j in range(order):
            node, weight = arb.legendre_p_root(order, j, weight=True)
            t = (left+right)//2 + (right-left)//2 * node
            symbol = acb(quarter, t/2).digamma().real - log_pi - 2
            symbol -= sum((amp * (t*shift).cos() for amp, shift in weights), arb(0))
            scalar = (right-left)//2 * weight * symbol / pi
            if not (scalar > 0 or scalar < 0):
                raise ArithmeticError("quadrature weight sign is not isolated")
            sign = 0 if scalar > 0 else 1
            factor_scale = abs(scalar).sqrt()
            bessel = _bessels(a*t, 2*(start+modes)-1)
            row = [factor_scale * s * jn
                   for s, jn in zip(norm, bessel[2*start:], strict=True)]
            for parity in (0, 1):
                factors[parity][sign].append(row[parity::2])

        reports = []
        for parity, (pos_rows, neg_rows) in enumerate(factors):
            pos, neg = arb_mat(pos_rows), arb_mat(neg_rows)
            hp, ep = enclosed_factor_gram(pos, fraction_bits)
            hm, em = enclosed_factor_gram(neg, fraction_bits)
            exact_gram = hp - hm
            error = (ep+em).upper()
            direct = pos.transpose()*pos - neg.transpose()*neg
            delta = direct - exact_gram
            comparison = max(sum((abs(delta[i, j]).upper() for j in range(modes)),
                                 arb(0)).upper() for i in range(modes))
            if not (all(x.is_exact() for x in exact_gram.entries()) and comparison <= error):
                raise ArithmeticError("the signed exact Gram does not match the Arb check")
            reports.append({
                "parity": parity, "positive_nodes": len(pos_rows), "negative_nodes": len(neg_rows),
                "quantization_operator_error_upper_dyadic": dyadic(error),
                "direct_difference_row_sum_upper_dyadic": dyadic(comparison),
            })
        entry_error = Fraction(16*(right-left)*10**41, 3 * 4**(2*order))
        return {
            "schema": "NUMERIA.P93V40.SPECTRAL_GRAM_AUDIT.1",
            "scope": "one quadrature panel; independent of the published Schur certificates",
            "frequency_panel": [left, right],
            "quadrature_order": order, "precision_bits": precision,
            "first_mode_per_parity": start+1, "mode_count_per_parity": modes,
            "fractional_bits": fraction_bits, "quadrature_entry_error_exact": str(entry_error),
            "sectors": reports,
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--out", type=Path)
    output.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = run()
    if args.verify:
        if result != json.loads(args.verify.read_text()):
            raise ValueError("the directed Gram audit differs from the replay")
        print(f"Verified {args.verify}")
    else:
        args.out.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
