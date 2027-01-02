"""Recompute analytic evidence in the pinned M196 replay environment."""

from pathlib import Path
import sys, flint
from flint import ctx
from binetaudit import check_moment
from primitive194 import K, coefficients
from certify import need
from compute194 import write
from produce196 import BASE, FLAGS
import arithmetic196, bridge196, obstruction196, weighted196


def audit():
    need(sys.version_info[:2] == (3, 12) and flint.__version__ == "0.9.0", "runtime")
    with ctx.workprec(768):
        c, C = coefficients(K)
        binet = dict(
            coefficients=list(map(str, c)),
            C=str(C),
            moments=[check_moment(j) for j in range(1, K + 3)],
        )
    return dict(
        stage="M196",
        base_commit=BASE,
        binet=binet,
        weighted=weighted196.audit(),
        obstruction=obstruction196.audit(),
        arithmetic=arithmetic196.audit(),
        bridge=bridge196.audit(),
        **dict.fromkeys(FLAGS, False)
    )


if __name__ == "__main__":
    write(audit(), Path(sys.argv[1]))
