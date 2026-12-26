"""Pinned dimensions, partition and scope for the two incremental proofs."""

from fractions import Fraction

CENTERS = (5, 7, 3, 11, 13, 2, 17, 19, 4, 8, 9, 16)
SCOPES = ("S30_bridge", "full_1050", "L2_certified", "L3_certified", "RH_certified")
CONFIGS = {
    144: (12, 640, (600, 3600, 8000), Fraction(3, 4)),
    160: (18, 850, (600, 3600, 8000, 12000), Fraction(3, 4)),
}


def certificate(params, stats, trials, target):
    side, den, cuts, share = CONFIGS[target]
    return dict(
        target=target,
        parity=params["p"],
        flint="0.9.0",
        head_max=160,
        overlaps=160**2,
        order=6,
        cuts=list(cuts),
        centers=list(CENTERS),
        side=side,
        width=f"1/{den}",
        rank=2 * len(CENTERS) * side,
        head=params,
        contact_bits=1152,
        work_bits=768,
        cholesky_bits=3072,
        nu="2^-32",
        y="1/64",
        accounting=stats,
        trials=trials,
        target_certified=all(t["status"] == "pass" for t in trials),
        **dict.fromkeys(SCOPES, False),
    )
