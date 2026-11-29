"""Extend the direct head while preserving verified interval checkpoints."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

from flint import arb_mat, ctx

from NUMERIA_P93V40.directional_assembly import assemble_directional_base
from NUMERIA_P93V40.edge_schur import edge_constants
from NUMERIA_P93V40.transfer import ball

from .budget import ORDER, ROOT, RANKS, digest, plan
from .checkpoint import load_checkpoint, save_checkpoint
from .gate import gate
from .join_gate import shifted_schur
from .model import assemble_head, explicit_columns, select_columns
from .scan import write
from .transfer_rank0 import transfer


CHECKPOINTS = (200, 400, 600, 800, 1000, 1250, 1500, 1750, 2000, 2250, 2500, 2750, 3000, 3150)
LABELS = ("base_even", "base_odd", "head_even", "head_odd")
ASSEMBLY_INPUTS = (
    "NUMERIA_P93V39/SHA256SUMS.txt", "NUMERIA_P93V40/assembly.py",
    "NUMERIA_P93V40/bessel_energy.py", "NUMERIA_P93V40/directional_assembly.py",
    "NUMERIA_P93V40/edge_schur.py", "NUMERIA_P93V40/edge_sinc.py",
    "NUMERIA_P93V48_DEFICIT/upgrade.py", "NUMERIA_P93V55_ADAPTIVE/model.py",
)


def checkpoint_context(data, modes, rank, bits):
    source = {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in ASSEMBLY_INPUTS}
    return {
        "plan_sha256": digest({"analytic_budget": data, "assembly_inputs": source}),
        "analytic_budget_sha256": digest(data), "modes": modes, "rank": rank, "precision_bits": bits,
        "cut": data["cut"], "low_frequency_cutoff": data["low_frequency_cutoff"],
        "width_exact": data["width_exact"], "quadrature_order": ORDER,
    }


def save_stage(directory, data, rank, bits, base, heads):
    n = base[0].nrows()
    path = directory/f"head-{n}-rank-{rank}-p{bits}.gz"
    context = checkpoint_context(data, n, rank, bits)
    matrices = dict(zip(LABELS, base+heads, strict=True))
    sha = save_checkpoint(path, matrices, context=context, symmetric=LABELS)
    restored, checked_digest = load_checkpoint(
        path, context=context, shapes={key:(n, n) for key in LABELS},
        symmetric=LABELS, expected_sha256=sha, live=matrices if n >= 1000 else None,
    )
    if n < 1000:
        for name, original in matrices.items():
            for i in range(n):
                for j in range(i+1):
                    if not restored[name][i, j].contains(original[i, j]):
                        raise ArithmeticError("checkpoint narrowed a live ball")
    sidecar = {"file": path.name, "data_sha256": checked_digest,
               "gzip_bytes": path.stat().st_size, "context": context,
               "restoration": "checked containment of every live triangular entry"}
    write(path.with_suffix(".json"), sidecar)
    return tuple(restored[key] for key in LABELS), sidecar


def resume_stage(path, sha, modes, rank, bits, data):
    mats, returned = load_checkpoint(
        path, context=checkpoint_context(data, modes, rank, bits),
        shapes={key:(modes, modes) for key in LABELS}, symmetric=LABELS, expected_sha256=sha,
    )
    return tuple(mats[key] for key in LABELS), returned


def progress(target, rank, bits, out, checkpoints, *, initial=(), resume=(), resume_proof=None,
             inherit_v49=False):
    if target not in CHECKPOINTS or rank not in RANKS or bits not in (512, 768, 1024):
        raise ValueError("unsupported head target, rank, or precision")
    if initial and resume:
        raise ValueError("choose one source for the initial intervals")
    if inherit_v49 and rank != 0:
        raise ValueError("the V49 Loewner transfer applies to rank zero")
    if resume_proof is not None and (not resume or rank != 0 or resume[2] >= target):
        raise ValueError("an authenticated rank-zero checkpoint must precede the new target")
    out.mkdir(parents=True, exist_ok=True)
    with ctx.workprec(bits):
        data = plan()
        inherited_limit = 0
        if inherit_v49:
            inherited = transfer()
            if inherited["plan_sha256"] != digest(data):
                raise ArithmeticError("the inherited proof belongs to a different model")
            if bits != 512:
                new_edge_remainder = edge_constants()[1]
                with ctx.workprec(512):
                    historical_edge_remainder = edge_constants()[1]
                if not new_edge_remainder <= historical_edge_remainder:
                    raise ArithmeticError("the new scalar edge debit exceeds the inherited debit")
            inherited_limit = inherited["largest_certified_prefix_per_parity"]
            write(out/"transfer_rank0.json", inherited)
        weight = ball(data["explicit_gram_weight_exact"])
        cross = explicit_columns(target, rank) if rank else ()
        base, heads, stages = (), (), []
        metadata, remainder, resumed_sha = {}, None, None
        previous_proof, previous_sha = None, None
        if resume:
            path, sha, n = resume
            if n not in CHECKPOINTS or n > target:
                raise ValueError("the resumed head is not a valid starting checkpoint")
            matrices, resumed_sha = resume_stage(path, sha, n, rank, bits, data)
            base, heads = matrices[:2], matrices[2:]
            del matrices
            if resume_proof is not None:
                from .handoff import verify_stage
                source = resume_proof.read_bytes()
                previous_proof = json.loads(source)
                verify_stage(previous_proof, n)
                prior = previous_proof["checkpoint"]
                if (prior["context"] != checkpoint_context(data, n, rank, bits)
                        or prior["data_sha256"] != resumed_sha):
                    raise ArithmeticError("the predecessor proof does not describe the restored checkpoint")
                previous_sha = sha256(source).hexdigest()
                write(out/"resumed_from.json", {"stage_sha256": previous_sha, "stage": previous_proof})
        elif initial:
            base, metadata = initial
            n = base[0].nrows()
            if n not in CHECKPOINTS or n > target:
                raise ValueError("invalid initial assembly dimensions")
        else:
            n = min(target, 600)
        for modes in (m for m in CHECKPOINTS if n + (resume_proof is not None) <= m <= target):
            started = perf_counter()
            if not base or base[0].nrows() < modes:
                base, metadata = assemble_directional_base(modes, bits, base, order=ORDER)
            if not heads or heads[0].nrows() < modes:
                heads, remainder = assemble_head(base, data, rank=rank, previous=heads)
            restored, checkpoint = save_stage(checkpoints, data, rank, bits, base, heads)
            base, heads = restored[:2], restored[2:]
            del restored
            if modes <= inherited_limit:
                rows = [{"parity": p, "status": "certified", "method": "v49_loewner",
                         "supporting_prefix": inherited_limit} for p in (0, 1)]
            else:
                rows = []
                previous_sectors = {s["parity"]: s for s in previous_proof["sectors"]} if previous_proof else {}
                for p in (0, 1):
                    columns = select_columns(cross, p, modes, rank) if rank else arb_mat(modes, 0)
                    if not rank and p in previous_sectors:
                        lower = previous_sectors[p]["whole_head_floor_lower_dyadic"]
                        attempt = shifted_schur(heads[p], previous_proof["modes"], lower)
                        result = attempt if attempt["status"] == "certified" else {
                            **gate(heads[p], columns, weight), "shifted_schur_attempt": attempt,
                        }
                    else:
                        result = gate(heads[p], columns, weight)
                    rows.append({"parity": p, **result})
            passed = all(row["status"] == "certified" for row in rows)
            stage = {
                "modes": modes, "metadata": metadata, "signed_new_columns_remainder": str(remainder),
                "checkpoint": checkpoint, "resumed_data_sha256": resumed_sha,
                "certified": passed, "sectors": rows,
            }
            if previous_proof is not None:
                stage["leading_stage_sha256"] = previous_sha
                stage["leading_checkpoint_data_sha256"] = previous_proof["checkpoint"]["data_sha256"]
            stages.append(stage)
            stage_file = out/f"stage_{modes}.json"
            write(stage_file, stage)
            write(out/"progression.json", {
                "schema": "NUMERIA.P93V55.DIRECT_HEAD.1", "cut": data["cut"],
                "precision_bits": bits, "selected_rank": rank, "quadrature_order": ORDER,
                "analytic_budget_sha256": digest(data), "stages": stages,
                "head_at_cut_certified": modes == data["cut"] and passed,
                "crossing_certified": False,
            })
            print({"mode":modes,"status":[row["status"] for row in rows],
                   "seconds":round(perf_counter()-started,3)}, flush=True)
            if not passed:
                return False
            if not rank and modes > inherited_limit:
                previous_proof = stage
                previous_sha = sha256(stage_file.read_bytes()).hexdigest()
        return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target", type=int, choices=CHECKPOINTS, default=600)
    parser.add_argument("--bits", type=int, choices=(512, 768, 1024), default=512)
    parser.add_argument("--rank", type=int, choices=RANKS, default=0)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--checkpoints", type=Path, required=True)
    parser.add_argument("--resume", type=Path)
    parser.add_argument("--resume-sha256")
    parser.add_argument("--resume-modes", type=int, choices=CHECKPOINTS)
    parser.add_argument("--resume-proof", type=Path,
                        help="authenticated previous rank-zero stage with a directed spectral floor")
    parser.add_argument("--inherit-v49", action="store_true", help="reuse audited rank-zero proofs through 2000")
    args = parser.parse_args()
    resume = args.resume, args.resume_sha256, args.resume_modes
    if any(resume) and not all(resume):
        parser.error("resumption requires the file, independently known digest, and dimensions")
    if args.inherit_v49 and args.rank:
        parser.error("the V49 Loewner transfer is available only for rank zero")
    success = progress(args.target, args.rank, args.bits, args.out, args.checkpoints,
                       resume=resume if args.resume else (), resume_proof=args.resume_proof,
                       inherit_v49=args.inherit_v49)
    raise SystemExit(0 if success else 2)


if __name__ == "__main__":
    main()
