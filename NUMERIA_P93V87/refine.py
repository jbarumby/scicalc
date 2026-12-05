"""Directed finer upper majorants on the three exceptional V86 blocks."""

import argparse
import csv
from fractions import Fraction as F
from io import StringIO
import json
from pathlib import Path

from flint import acb, arb, ctx
import numpy as np

from NUMERIA_P93V85.prime23 import ball, endpoint, prime_terms, trial_width

from .localization import HEAVY, HEAVY_SUPPORTS
from .phase import ceil, require
from .provenance import read_table


SUBDIVISIONS = 64
DENSITY_SCALE = 1_000_000
KERNEL_SCALE = 2**40


def _subcells(parents, divisions):
    """Rational step function majorizing the true deficit on supplied cells."""
    step = F(1, 16*divisions)
    terms = prime_terms()
    pi = arb.pi()
    curvature = sum((amp*w*w for w, amp in terms), arb(0))
    fine = []
    for left, old in parents:
        for index in range(divisions*left, divisions*(left+1)):
            l = index*step
            arch_low = acb(arb(1)/4, ball(l)/2).digamma().real-pi.log()
            middle = ball(l+step/2)
            center, derivative = arb(0), arb(0)
            for w, amp in terms:
                sine, cosine = (w*middle).sin_cos()
                center += amp*cosine
                derivative -= amp*w*sine
            upper = 2-arch_low+center+abs(derivative)*ball(step/2)+curvature*ball(step*step/8)
            density = min(old, max(0, ceil(DENSITY_SCALE*endpoint(upper.upper()))))
            fine.append((index, density))
    return fine


def _kernel_table(width, step, maximum):
    """Bound positive sinc at the closest points in neighboring cells."""
    pi, a = arb.pi(), ball(width)
    require(a*ball((maximum+1)*step) < pi, "positive decreasing sinc on this block")
    values = []
    for j in range(maximum+1):
        x = ball(max(0, j-1)*step)
        value = a/pi if x.is_zero() else (a*x).sin()/(pi*x)
        values.append(ceil(KERNEL_SCALE*endpoint(value.upper())))
    return np.array(values, dtype=np.int64)


def _block(width, parents, divisions):
    step = F(1, 16*divisions)
    rows = _subcells(parents, divisions)
    kept = [(j, d) for j, d in rows if d > 0]
    require(bool(kept), "nonempty fine majorant")
    indices, density = np.array(kept, dtype=np.int64).T
    table = _kernel_table(width, step, int(indices[-1]-indices[0]))
    reflect = ceil(KERNEL_SCALE*endpoint((1/(2*arb.pi()*ball(int(indices[0])*step))).upper()))
    kernel = table[np.abs(indices[:, None]-indices)]+reflect
    # Floating point only proposes positive scaling. Replay every Schur row
    # with Python integers and the already rounded-up kernel.
    mat = kernel.astype(float)*(density.astype(float)*float(step)/DENSITY_SCALE)/KERNEL_SCALE
    scale = np.ones(len(kept))
    for _ in range(20):
        scale = mat@scale
        scale /= scale.max()
    weights = [max(1, round(float(w)*2**30)) for w in scale]
    weighted_mass = np.array([int(d)*w for d, w in zip(density, weights, strict=True)], dtype=object)
    rowsums = kernel.astype(object)@weighted_mass
    bound = max(F(int(r), w*KERNEL_SCALE*DENSITY_SCALE)*step
                for r, w in zip(rowsums, weights, strict=True))
    # The accepted number is rounded outward on a reproducible rational lattice.
    bound = F(ceil(bound*10**8), 10**8)
    mid = F(parents[0][0]+parents[-1][0]+1, 32)
    moments = {
        str(power): str(sum(
            F(d, DENSITY_SCALE*(power+1))*(((j+1)*step-mid)**(power+1)-(j*step-mid)**(power+1))
            for j, d in rows
        ))
        for power in (6, 8)
    }
    return {
        "fine_cell_count": len(rows), "positive_fine_cell_count": len(kept),
        "old_mass_exact": str(F(sum(d for _, d in parents), 16*DENSITY_SCALE)),
        "fine_mass_upper_exact": str(F(int(density.sum()), DENSITY_SCALE)*step),
        "both_parities_operator_norm_upper_exact": str(bound),
        "midpoint_exact": str(mid), "centered_even_moments_exact": moments,
        "below_two": bound < 2,
    }


def replay():
    cells = {}
    for left, right, density in csv.reader(StringIO(read_table().decode("ascii"))):
        if left == "left16":
            continue
        cells[int(left)] = int(density)
    width = trial_width()
    with ctx.workprec(192):
        blocks = []
        for ident, (left, right) in zip(HEAVY, HEAVY_SUPPORTS, strict=True):
            require(all(j in cells for j in range(left, right)), "authenticated exceptional block geometry")
            parents = [(j, cells[j]) for j in range(left, right)]
            blocks.append({"block": ident, "support_units_16": [left, right],
                           **_block(width, parents, SUBDIVISIONS)})
    return {
        "schema": "NUMERIA.P93V87.LOCAL_DEFICIT_REFINEMENT.1", "width_exact": str(width),
        "grid_subdivisions_per_old_cell": SUBDIVISIONS, "blocks": blocks,
        "global_localization_recertified_with_refinement": False,
        "scope": "upper majorants on three intervals; the archived V86 table is unchanged",
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    app = cli.add_mutually_exclusive_group(required=True)
    app.add_argument("--verify", type=Path)
    app.add_argument("--out", type=Path)
    args = cli.parse_args()
    data = replay()
    if args.verify:
        require(data == json.loads(args.verify.read_bytes()), "refined local bounds differ")
        print(f"Verified {args.verify}")
    else:
        args.out.write_text(json.dumps(data, indent=2)+"\n", encoding="utf-8")
