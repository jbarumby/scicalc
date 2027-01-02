"""Arb producer for one physical M196 sector. No reference output is read."""

from fractions import Fraction as Q
from pathlib import Path
import sys, json
import flint
from flint import arb, arb_mat, ctx
import contact196, head, window, recovery as m, bridge as b, direct, powers
from geometry196 import H, WIDTHS, setup, band_check, END
from binetaudit import check_boundary, expansion
from certify import need, upper, lower, ball
from assembly import box
import produce195 as old
from produce195 import reduced, diagnostic, schur, Y
from compute194 import write

BASE = "59fe94461f573812e71e1f237cc3e20348d4f46b"
FLAGS = (
    "S30_bridge",
    "full_1050",
    "L2_certified",
    "L3_certified",
    "RH_certified",
    "arbitrary_windows_certified",
)


def assemble(tag, p):
    width = WIDTHS[tag]
    params, raw = window.assemble(width, p)
    _, params["cap"] = contact196.cap(width)
    return params, [head.canonical(A) for A in raw]


class FactorizationInconclusive(ArithmeticError):
    """The proof budget was exhausted without a certified sign."""


def failure(exc):
    if isinstance(exc, FactorizationInconclusive):
        return dict(status="factorization_inconclusive", attempts=exc.args[0])
    if isinstance(exc, ArithmeticError) and str(exc) in {
        "Schur residual inconclusive",
        "principal complement",
        "no certified negative direction",
        "Gram residual exceeds shift",
    }:
        return dict(status="factorization_inconclusive", reason=str(exc))
    return dict(status="computational_error", cause=type(exc).__name__, reason=str(exc))


def factor(M, p, s):
    """A failed shifted pivot is not a negative sign. Retry with less shift."""
    tries = []
    for bits, prec in (
        (536 - 12 * p, 1536),
        (552 - 12 * p, 1792),
        (584 - 12 * p, 2048),
    ):
        with ctx.workprec(prec):
            delta = arb((1, -bits))
            try:
                cert = direct.gram_test(M, delta, reserve=s)
                tries.append(dict(bits=bits, precision=prec, status=cert["status"]))
                return cert, tries, delta
            except (ArithmeticError, ZeroDivisionError) as exc:
                tries.append(
                    dict(
                        bits=bits,
                        precision=prec,
                        status="factorization_inconclusive",
                        reason=str(exc),
                    )
                )
    raise FactorizationInconclusive(tries)


def produce(tag, p, profile, params, mats):
    width = WIDTHS[tag]
    need(
        params["p"] == p
        and Q(params["width"]) == width
        and params["bits"] == b.HEAD_BITS,
        "head",
    )
    need(
        profile == "base" or (profile == "balanced" and tag == "172" and p == 0),
        "reserve domain",
    )
    exponent = 54 if profile == "balanced" else 49
    bands = band_check(tag, p, params["cap"]["cap"])
    data = m.collect(params, mats)
    stats = data.stats
    active = contact196.active(width)
    need(stats["spatial"]["signed_shifts"] == 2 * len(active), "shift count")
    boundary = check_boundary(width, p, H, H, expansion(20)[0])
    need(
        boundary["count"] == stats["spatial"]["boundary_entries"] == 210,
        "inverse power correction",
    )
    print("assembled", tag, p, flush=True)
    N, trial, B = reduced(mats[0], data)
    with ctx.workprec(1536):
        M, change = powers.refine(
            N, width, p, H, stats, {"status": "unevaluated"}, exponent=exponent
        )
        del N
        s = arb((1, -exponent))
        cert, attempts, delta = factor(M, p, s)
        i = cert.get("index", 0)
        print("Gram", tag, p, cert["status"], i, flush=True)
        extra = {}
        status = "certified_positive"
        if cert["status"] == "negative_minorant":
            status = "negative_direction_of_minorant"
            original = old.RESERVE
            try:
                old.RESERVE = exponent
                extra["diagnostic"] = diagnostic(mats[0], data, B, M, p, width, cert)
            finally:
                old.RESERVE = original
        del B, data
        if status != "certified_positive":
            n = m.S - i - 1
            complement = direct.gram_test(
                b.block(M, i + 1, i + 1, n, n), delta, reserve=s
            )
            need(complement["status"] == "positive", "principal complement")
            extra["restriction"] = dict(start=i + 1, certificate=complement)
        sigma = schur(M, i, delta)
        need(
            (int(sigma["sigma_lower"]["dyadic"][0]) > 0)
            == (status == "certified_positive"),
            "Schur sign",
        )
    return dict(
        stage="M196",
        base_commit=BASE,
        tag=tag,
        profile=profile,
        parity=p,
        head=params,
        active=[list(t) for t in active],
        probes=contact196.probes(width),
        cut=H,
        bands=list(m.CUTS),
        band_check=bands,
        translations=m.R,
        log_columns=m.LIFT,
        young=str(Y),
        order=6,
        order_binet=20,
        angular_rank=20,
        bits=[b.HEAD_BITS, b.PROJECTION_BITS, b.CONTACT, b.WORK, 2560, 1536],
        reference_panel_end=END[tag],
        boundary=boundary,
        accounting=stats,
        proposal=trial,
        refinement=change,
        certificate=cert,
        status=status,
        attempts=attempts,
        schur=sigma,
        **extra,
        **dict.fromkeys(FLAGS, False)
    )


def main():
    need(sys.version_info[:2] == (3, 12) and flint.__version__ == "0.9.0", "runtime")
    tag, parity, profile, dest = sys.argv[1:]
    p = int(parity)
    with setup(tag, profile):
        write(produce(tag, p, profile, *assemble(tag, p)), Path(dest))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(json.dumps(failure(exc), sort_keys=True), file=sys.stderr)
        raise
