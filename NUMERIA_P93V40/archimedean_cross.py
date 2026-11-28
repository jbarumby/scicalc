"""Directed bounds for two archimedean terms between Legendre blocks."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, arb_mat, ctx

from .assembly import WIDTH, _ball
from .transfer import dyadic


WITNESS = Path(__file__).with_name("edge_schur_finite_200.json")


def endpoint_log_cross(head_modes, tail_stop, parity):
    """Enclose Q[-log(a²-x²)/2]P, with rows ending at tail_stop."""
    if (type(head_modes) is not int or type(tail_stop) is not int
            or not 0 < head_modes < tail_stop or parity not in (0, 1)):
        raise ValueError("expected a nonempty pair of parity blocks")
    degrees = range(parity, 2*tail_stop, 2)
    lambdas = [n*(n+1) for n in degrees]
    scales = [arb(2*n+1).sqrt() for n in degrees]
    return arb_mat([
        [scales[i]*scales[j]/(lambdas[i]-lambdas[j]) for j in range(head_modes)]
        for i in range(head_modes, tail_stop)
    ])


def endpoint_log_tail_bound(coefficients, first_mode, parity, terms=64):
    """Bound the tail norm for one direction via endpoint-weighted moments."""
    if not (0 < len(coefficients) <= first_mode and parity in (0, 1) and terms > 0):
        raise ValueError("the tail must start beyond the supplied coefficients")
    first_degree = 2*first_mode+parity
    first_lambda = first_degree*(first_degree+1)
    degrees = range(parity, 2*len(coefficients), 2)
    ratios = [arb(n*(n+1))/first_lambda for n in degrees]
    scaled = [c*arb(2*n+1).sqrt() for n, c in zip(degrees, coefficients, strict=True)]
    bound = arb(0)
    for _ in range(terms):
        bound += abs(sum(scaled, arb(0))).upper()
        scaled = [c*r for c, r in zip(scaled, ratios, strict=True)]
    bound += sum((abs(c).upper()/(1-r) for c, r in zip(scaled, ratios, strict=True)), arb(0))
    return (bound/first_degree).upper()


def regular_kernel_cross_bound(head_modes, first_mode, width=WIDTH):
    """Use the Bernstein ellipse on [0,2a] and polynomial bandwidth."""
    if not 0 < head_modes < first_mode:
        raise ValueError("the tail must start beyond the supported modes")
    a, eighth = _ball(width), arb(1)/8
    if not (0 < a < arb(7)/5 and arb(8)/3 < arb.pi()
            and (arb(3).sqrt()/8).sin() > eighth and (arb(8)/3).sin() > eighth
            and 4*(arb(5)/2).exp()+2 < 60):
        raise ArithmeticError("the regular kernel ellipse verification did not close")
    degree = 2*(first_mode-head_modes)-2
    return (80*a*arb(4)**(-degree)).upper()


def witness_audit():
    raw = WITNESS.read_bytes()
    probe = json.loads(raw)["sectors"][0]["scalar_gate_probe"]
    evidence = probe["rayleigh_check"]
    if not evidence["proven_below_requested_margin"]:
        raise ArithmeticError("the published dyadic witness was not isolated")
    with ctx.workprec(1024):
        data = [arb((int(m), e)) for m, e in evidence["witness_dyadic"]]
        support = probe["support_modes"]
        if not all(x.is_exact() for x in data) or any(not x.is_zero() for x in data[support:]):
            raise ArithmeticError("invalid source witness")
        norm = sum((x*x for x in data), arb(0)).sqrt()
        if not norm > 0:
            raise ArithmeticError("a zero witness cannot be normalized")
        v = [x/norm for x in data[:support]]
        results = []
        for cut in (370, 600):
            log = endpoint_log_tail_bound(v, cut, 0, terms=80)
            regular = (regular_kernel_cross_bound(support, cut) *
                       sum((abs(x).upper()**2 for x in v), arb(0)).sqrt()).upper()
            results.append({
                "first_complement_mode_index": cut,
                "endpoint_log_cross_norm_upper_dyadic": dyadic(log),
                "regular_kernel_cross_norm_upper_dyadic": dyadic(regular),
            })
        return {
            "schema": "NUMERIA.P93V40.ARCHIMEDEAN_WITNESS_CROSS.1",
            "source_sha256": sha256(raw).hexdigest(),
            "scope": "normalized even witness; archimedean cross only",
            "precision_bits": 1024, "geometric_moment_terms": 80,
            "support_modes": support, "results": results,
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--out", type=Path)
    output.add_argument("--verify", type=Path)
    args = parser.parse_args()
    actual = witness_audit()
    if args.verify:
        if actual != json.loads(args.verify.read_text()):
            raise ValueError("the directed archimedean audit differs from the replay")
        print(f"Verified {args.verify}")
    else:
        args.out.write_text(json.dumps(actual, indent=2) + "\n")


if __name__ == "__main__":
    main()
