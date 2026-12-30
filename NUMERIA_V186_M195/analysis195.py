"""Regenerate all non-matrix evidence under replay195.inputs."""

from pathlib import Path
from math import comb
from fractions import Fraction as Q
import sys, flint
from flint import ctx, arb
from binetaudit import check_moment
from primitive194 import K, coefficients
from certify import need
from compute194 import write
from produce195 import BASE, FLAGS
import arithmetic195, bridge195, uniform195, sampling195


def audit():
    need(sys.version_info[:2] == (3, 12) and flint.__version__ == "0.9.0", "runtime")
    with ctx.workprec(768):
        c, C = coefficients(K)
        binet = dict(
            coefficients=list(map(str, c)),
            C=str(C),
            moments=[check_moment(j) for j in range(1, K + 3)],
        )
        # The limiting ratio in SAMPLING, section 1. These are identities of constants.
        power = sum(Q((-1) ** k * comb(2, k), 2 + k) for k in range(3))
        pulse = 4 * arb.pi() / 3
        limit = pulse / (4 * arb.pi() ** 2 * (1 + 2 * (arb(1) / 12)))
        need(
            power == Q(1, 12)
            and limit.overlaps(2 / (7 * arb.pi()))
            and (1 / (2 * arb.pi() * limit)).contains(arb(7) / 4),
            "sampling constants",
        )
        sampling = dict(
            pairs=sampling195.audit(),
            second_moment=str(power),
            density_times_pi="2/7",
            threshold="7/4",
            conditional_on_RH=True,
            unconditional_global_floor=False,
        )
    return dict(
        stage="M195",
        base_commit=BASE,
        binet=binet,
        uniform=uniform195.audit(),
        sampling=sampling,
        arithmetic=arithmetic195.audit(),
        bridge=bridge195.audit(),
        **dict.fromkeys(FLAGS, False)
    )


if __name__ == "__main__":
    write(audit(), Path(sys.argv[1]))
