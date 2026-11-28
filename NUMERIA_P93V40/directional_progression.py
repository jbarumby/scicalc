"""Prove nested prefixes of the directional Schur condition at cutoff 3309."""

import argparse
import json
from pathlib import Path

from flint import arb_mat, ctx

from .assembly import WIDTH
from .directional_assembly import assemble_directional_base
from .directional_join import directional_join
from .edge_direction import directional_cross_majorant
from .edge_schur import OMEGA, _decode, complement_budget, edge_constants
from .edge_sinc import endpoint_coefficients
from .prefix import _head_digest


INFINITE_CUT = 3309
TARGETS = (400, 600, 800, 1000)


def from_assembly(base, metadata, split, bits, inherited=()):
    modes = base[0].nrows()
    if not 0 < split < modes:
        raise ValueError("the join requires a nontrivial split")
    budget = {row["parity"]: row for row in complement_budget()["results"]
              if row["modes"] == INFINITE_CUT}
    if len(budget) != 2 or not all(row["tail_certified_by_bound"] for row in budget.values()):
        raise ArithmeticError("the infinite tail gate did not close")
    with ctx.workprec(bits):
        _, epsilon, _ = edge_constants()
        endpoints = endpoint_coefficients(modes, width=WIDTH, omega=OMEGA)
        corrected, records = [], []
        for parity, (matrix, endpoint) in enumerate(zip(base, endpoints, strict=True)):
            row = budget[parity]
            cross = _decode(row["cross_majorant_multiplier_upper_dyadic"])
            rank = _decode(row["required_head_endpoint_weight_upper_dyadic"])
            u = arb_mat(modes, 1, endpoint)
            head = matrix - directional_cross_majorant(modes, INFINITE_CUT, parity)*cross
            head -= (u*u.transpose())*rank
            for i in range(modes):
                head[i, i] -= epsilon
            if inherited:
                previous = inherited[parity]
                if previous.nrows() != split or previous.ncols() != split:
                    raise ValueError("the retained block must match the join split")
                for i in range(split):
                    for j in range(i + 1):
                        previous_entry = previous[i, j]
                        if not previous_entry.overlaps(head[i, j]):
                            raise ArithmeticError("the reconstructed correction missed a retained entry")
                        head[i, j] = head[j, i] = previous_entry
            checked = directional_join(head, split)
            records.append({
                "parity": parity,
                "corrected_head_sha256": _head_digest(head),
                **({"retained_head_sha256": _head_digest(inherited[parity])} if inherited else {}),
                **checked,
            })
            corrected.append(head)
    return tuple(corrected), {
        "modes_per_parity": modes,
        "leading_block_per_parity": split,
        **metadata,
        "certified": all(row["status"] == "certified" for row in records),
        "sectors": records,
    }


def progression_from_stages(stages, bits, order, target):
    return {
        "schema": "NUMERIA.P93V40.DIRECTIONAL_PROGRESSION.1",
        "scope": "leading compressions of the directional condition, with infinite cutoff fixed",
        "infinite_cutoff_per_parity": INFINITE_CUT,
        "precision_bits": bits,
        "quadrature_order": order,
        "requested_largest_prefix": target,
        "stages": stages,
    }


def run(target=600, bits=512, order=120):
    if target not in TARGETS:
        raise ValueError("supported checkpoints are 400, 600, 800 and 1000")
    base, retained, next_split = (), (), 200
    stages = []
    for modes in TARGETS[:2]:
        base, metadata = assemble_directional_base(modes, bits, base, order=order)
        retained, report = from_assembly(base, metadata, next_split, bits, retained)
        stages.append(report)
        if not report["certified"] or modes == target:
            return progression_from_stages(stages, bits, order, target)
        next_split = modes
    full, metadata = assemble_directional_base(target, bits, base, order=order)
    for modes in TARGETS[2:]:
        block = full if modes == target else tuple(
            arb_mat([[matrix[i, j] for j in range(modes)] for i in range(modes)])
            for matrix in full
        )
        retained, report = from_assembly(
            block, {**metadata, "assembled_columns_through": target},
            next_split, bits, retained,
        )
        stages.append(report)
        if not report["certified"] or modes == target:
            break
        next_split = modes
    return progression_from_stages(stages, bits, order, target)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--modes", type=int, choices=TARGETS, default=600)
    parser.add_argument("--bits", type=int, default=512)
    parser.add_argument("--order", type=int, default=120)
    io = parser.add_mutually_exclusive_group(required=True)
    io.add_argument("--out", type=Path)
    io.add_argument("--verify", type=Path)
    args = parser.parse_args()
    if args.verify:
        expected = json.loads(args.verify.read_text())
        if expected["schema"] != "NUMERIA.P93V40.DIRECTIONAL_PROGRESSION.1":
            raise ValueError("unexpected progression certificate schema")
        actual = run(expected["requested_largest_prefix"], expected["precision_bits"],
                     expected["quadrature_order"])
        if actual != expected:
            raise ValueError("the certified progression differs from the replay")
        print(f"Verified {args.verify}")
    else:
        actual = run(args.modes, args.bits, args.order)
        args.out.write_text(json.dumps(actual, indent=2) + "\n")
        print([(stage["modes_per_parity"], stage["certified"]) for stage in actual["stages"]])


if __name__ == "__main__":
    main()
