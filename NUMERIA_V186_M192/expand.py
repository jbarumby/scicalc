"""Rebuild the M176 and M192 trials and certify the low-mode extension."""

import json
from pathlib import Path
import sys
import flint

import bridge as b
from verify192 import SCOPES, TRIALS, EXPONENTS, verify


def certify_trials(params, M, stats):
    p = params["p"]
    trials = []
    for (h, j), bits in zip(TRIALS, EXPONENTS[p], strict=True):
        t = b.test(M, h, j, bits)
        b.need(t is not None, f"unresolved h={h}, J={j}, parity={p}")
        trials.append(t)
        print("pass", p, h, j, t["physical"]["decimal_down"], flush=True)
    return dict(
        parity=p,
        flint=flint.__version__,
        head_max=b.H,
        head=params,
        bits=[b.PROJECTION_BITS, b.CONTACT, b.WORK, 3072],
        cuts=[b.BASE, *b.CUTS],
        tests=[b.BASE, b.STOP],
        rank=b.STOP - b.BASE,
        order=6,
        inverse_order=b.ORDER,
        y="1/64",
        overlaps=[b.H**2, b.H**2, b.H * (b.STOP - b.BASE)],
        accounting=stats,
        trials=trials,
        obstruction=b.obstruction(M),
        target_certified=True,
        **dict.fromkeys(SCOPES, False),
    )


def solve(p):
    b.need(p in (0, 1) and flint.__version__ == "0.9.0", "environment")
    with b.configured():
        params, values = b.head.assemble(p)
        matrices = [b.head.canonical(x) for x in values]
        del values
        bands = b.collect(params, matrices)
        M, stats = b.reduce_tail(params, matrices, bands)
        del bands
        result = certify_trials(params, M, stats)
        verify(result, p)
        return result


if __name__ == "__main__":
    result = solve(int(sys.argv[1]))
    with Path(sys.argv[2]).open("x", encoding="utf-8", newline="\n") as stream:
        stream.write(json.dumps(result, indent=2, sort_keys=True) + "\n")
