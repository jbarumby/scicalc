"""Independent dyadic and geometric consequences of the S37 certificate."""

from fractions import Fraction as Q
from flint import arb, ctx
import json
import sys
import bridge193
from historical import recreate, J_PIN
from check_r1 import read_json, verify_files, up, down, iv
from certify import SOURCE, HYBRID_SOURCE, need, ball
from assembly import box
from produce import BASE, R1, FLAGS, encode
from window import ORIGINAL, WIDTHS, terms
from widthcap import recover_original, support


def dyadic_proof(source, p):
    recovered = source["M192R1"]["cases"][1]
    d = recovered["diagnosis"]
    ell = Q(2) ** -(372, 360)[p]
    delta = Q(2) ** -(376, 364)[p]
    k, n = (181, 174)[p], (12, 10)[p]
    need(down(d["A"]["ell"]) == ell and down(d["physical_floor"]) == delta, "floor")
    trial = d["refined_trial"]
    q = iv(trial["trial"])[0]
    residual = up(trial["norm2_squared_upper"])
    square = iv(recovered["refined_direction"]["norm_squared"])[1] - 1
    need(q > Q(2) ** -n + Q(2) ** -18, "q")
    need(
        0 <= residual < ell * Q(2) ** -480 and 0 <= square < 2 ** (2 * k),
        "residual and point",
    )
    need(
        delta <= ell / 4
        and delta * (1 + 2 * 2 ** (2 * k)) <= Q(2) ** -n < q - 2 * residual / ell,
        "triangular estimate",
    )
    return dict(
        parity=p,
        k=k,
        n=n,
        delta=str(delta),
        ell=str(ell),
        residual_ratio_below="1/2^480",
        sigma_above=str(Q(2) ** -n),
    )


def contacts(width, p):
    """Low-degree check from integration on the actual contact interval."""
    with ctx.workprec(768):
        a = ball(width)
        powers = terms(width)
        need(powers == support(width), "powers")
        ans = []
        for q, r in ((23, 23), (25, 5), (27, 3)):
            gap = 2 * a - arb(q).log()
            need((gap > 0) == ((q, r) in powers) and not gap.contains(0), "contact")
            length = gap / a if gap > 0 else arb(0)
            y = arb(q).log() / a
            integral = length if p == 0 else (length**3 - 3 * y * y * length) / 4
            entry = -arb(r).log() / arb(q).sqrt() * integral
            ans.append(
                dict(
                    power=q, prime=r, signed_gap=box(gap), signed_head_entry=box(entry)
                )
            )
        return ans


def audit():
    verify_files(R1)
    records = [read_json((R1 / f"sector-{p}.json").read_bytes()) for p in range(2)]
    caps = [r["M192R1"]["head"]["cap"] for r in records]
    need(caps[0] == caps[1], "common spatial cap")
    seed = json.loads((SOURCE / HYBRID_SOURCE).read_bytes())["spatial_schur"]["weights"]
    cap = recover_original(ORIGINAL, seed, caps[0])
    print("M192R1 spatial audit", cap["peak_cell"], flush=True)
    old = recreate()
    geometry = bridge193.audit(old)
    need(Q(geometry["width"]) == ORIGINAL, "geometry width")
    return dict(
        stage="M193-S37",
        base_commit=BASE,
        J3600_member_sha256=J_PIN,
        geometry=geometry,
        spatial=cap,
        dyadic=[dyadic_proof(r, p) for p, r in enumerate(records)],
        contacts={
            tag: [contacts(width, p) for p in (0, 1)] for tag, width in WIDTHS.items()
        },
        **dict.fromkeys(FLAGS, False),
    )


if __name__ == "__main__":
    from pathlib import Path

    with Path(sys.argv[1]).open("xb") as stream:
        stream.write(encode(audit()))
