"""Assemble and test the 200/400 mode prime-19 heads after analytic validation."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import factorial
from pathlib import Path
from time import perf_counter

from flint import arb, arb_mat, ctx

from NUMERIA_P93V40 import assembly as kernels
from NUMERIA_P93V40.edge_sinc import endpoint_coefficients
from NUMERIA_P93V40.precondition import certify_by_congruence
from NUMERIA_P93V40.prefix import _head_digest
from NUMERIA_P93V55_ADAPTIVE.checkpoint import load_checkpoint, save_checkpoint

from .audit import plan, write
from .quadrature import ElevenTermSymbol, ORDER, PANELS, ball
from .source import require


STAGES = (200, 400)
BITS = 512
LABELS = ("head_even", "head_odd")
ROOT = Path(__file__).resolve().parents[1]
ENCLOSURE_SOURCES = (
    "NUMERIA_P93V40/assembly.py", "NUMERIA_P93V40/bessel_energy.py", "NUMERIA_P93V40/edge_sinc.py",
    "NUMERIA_P93V55_ADAPTIVE/checkpoint.py", "NUMERIA_P93V81/source.py", "NUMERIA_P93V81/audit.py",
    "NUMERIA_P93V81/coupling.py", "NUMERIA_P93V81/localization.py", "NUMERIA_P93V81/quadrature.py", "NUMERIA_P93V81/pilot.py",
)


def _canonical_digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def context(analytic, modes):
    sources = {name: sha256((ROOT / name).read_bytes()).hexdigest() for name in ENCLOSURE_SOURCES}
    return {"plan_sha256": _canonical_digest({"analytic": analytic, "sources": sources}),
            "modes": modes, "bits": BITS, "width_exact": analytic["coupling"]["width_exact"],
            "cut": analytic["coupling"]["cut_per_parity"], "scheme": analytic["pilot_localization_scheme"]}


def _spectral(modes, previous, width):
    a, pi = ball(width), arb.pi()
    symbol = ElevenTermSymbol()
    roots = [arb.legendre_p_root(ORDER, j, weight=True) for j in range(ORDER)]
    require(all(w > 0 for _, w in roots) and all(x[0] > y[0] for x, y in zip(roots, roots[1:])),
            "GL nodes and positive weights")
    norms = [(-1)**(n//2)*(2*a*(2*n+1)).sqrt() for n in range(2*modes)]
    new = modes-previous
    totals = [arb_mat(modes, new), arb_mat(modes, new)]
    rows, weighted = [[], []], [[], []]

    def flush():
        length = len(rows[0])//modes
        if length:
            for p in (0, 1):
                totals[p] += arb_mat(length, modes, rows[p]).transpose() * arb_mat(length, new, weighted[p])
                rows[p].clear()
                weighted[p].clear()

    for left, right in PANELS:
        middle, radius = ball((left+right)/2), ball((right-left)/2)
        for node, weight in roots:
            t = middle+radius*node
            values = kernels._bessels(a*t, 2*modes-1)
            factor = radius*weight*symbol(t)/pi
            for p in (0, 1):
                row = [norms[j]*values[j] for j in range(p, 2*modes, 2)]
                rows[p].extend(row)
                weighted[p].extend(factor*v for v in row[previous:])
        if len(rows[0]) >= 128*modes:
            flush()
    flush()
    return totals


def _gram(endpoints, modes, width, previous):
    historic_width = kernels.WIDTH
    try:
        kernels.WIDTH = width
        return kernels.band_gram(endpoints, modes, inherited_modes=previous)
    finally:
        kernels.WIDTH = historic_width


def _band_endpoints(coupling):
    weights = {}
    for row in coupling["bands"]:
        coefficient = Fraction(row["schur_gram_coefficient_upper_exact"])
        left, right = row["left"], row["right"]
        weights[left] = weights.get(left, 0)-coefficient
        weights[right] = weights.get(right, 0)+coefficient
    return [(t, w) for t, w in sorted(weights.items()) if t and w]


def assemble(modes, analytic, endpoints, prior=()):
    require(analytic["analytical_budgets_verified"] is True and modes in STAGES,
            "analytic gates and pilot dimensions only")
    previous = prior[0].nrows() if prior else 0
    require(not prior or (len(prior) == 2 and previous < modes
                          and all(m.nrows() == m.ncols() == previous for m in prior)), "inherited shape")
    outer = analytic["coupling"]
    width = Fraction(outer["width_exact"])
    raw = _spectral(modes, previous, width)
    print("GL120 blocks assembled", flush=True)
    weighted = _gram(endpoints, modes, width, previous)
    print("localized deficit blocks assembled", flush=True)
    debit = _gram(_band_endpoints(outer), modes, width, previous)
    edge = ball(outer["edge_total_coefficient_upper_exact"])
    border = endpoint_coefficients(modes, width=width, omega=outer["edge_cutoff"])
    a = ball(width)
    z = a/2
    pole_scale = (arb.pi()/(2*z)).sqrt()
    poles = [pole_scale*(2*a*(2*n+1)).sqrt()*z.bessel_i(arb(2*n+1)/2) for n in range(2*modes)]
    scalar = ball(outer["edge_epsilon_upper_exact"])
    pole_schur = outer["pole_schur_debit"]
    scalar += ball(Fraction(pole_schur["numerator"], factorial(pole_schur["factorial_argument"])**2)
                   / Fraction(pole_schur["denominator_scale_exact"]))
    quadrature_error = arb(0, ball(analytic["quadrature"]["entry_error_upper_exact"]).upper())
    heads = [arb_mat(modes, modes) for _ in LABELS]
    for p, head in enumerate(heads):
        for j in range(previous):
            for i in range(j+1):
                head[i, j] = head[j, i] = prior[p][i, j]
        for j in range(previous, modes):
            col = j-previous
            for i in range(j+1):
                value = raw[p][i, col]
                if i >= previous:
                    value = value.intersection(raw[p][j, i-previous])
                value += quadrature_error + 2*(-1)**p*poles[2*i+p]*poles[2*j+p]
                value -= weighted[p][i, col] + debit[p][i, col] + edge*border[p][i]*border[p][j]
                if i == j:
                    # Both pilots live entirely inside the localization span 600.
                    value += 2-scalar
                require(value.is_finite(), "finite Arb entry")
                head[i, j] = head[j, i] = value
    return tuple(heads)


def _checkpoint(directory, heads, data, modes):
    file = directory / f"prime19-v81-{modes}-p{BITS}.gz"
    ctx0 = context(data, modes)
    matrices = dict(zip(LABELS, heads, strict=True))
    sha = save_checkpoint(file, matrices, context=ctx0, symmetric=LABELS)
    _, restored = load_checkpoint(file, context=ctx0, shapes={label: (modes, modes) for label in LABELS},
                                  expected_sha256=sha, symmetric=LABELS, live=matrices)
    sidecar = {"file": file.name, "data_sha256": restored, "context": ctx0, "gzip_bytes": file.stat().st_size}
    write(file.with_suffix(".json"), sidecar)
    return sidecar


def run(target, scheme, out, checkpoint_dir=None, resume=None):
    with ctx.workprec(BITS):
        analytic, endpoints = plan(scheme=scheme)
        prior = ()
        if resume:
            require(target == 400, "a 200 mode checkpoint can only resume the 400 mode pilot")
            path, sha = resume
            matrices, _ = load_checkpoint(path, context=context(analytic, 200),
                                          shapes={label: (200, 200) for label in LABELS},
                                          symmetric=LABELS, expected_sha256=sha)
            prior = tuple(matrices[label] for label in LABELS)
        started = perf_counter()
        heads = assemble(target, analytic, endpoints, prior)
        elapsed = round(perf_counter()-started, 3)
        sizes = [m for m in STAGES if m <= target]
        sectors = [{"parity": index, "head_sha256": _head_digest(head),
                    **certify_by_congruence(head, sizes, 0, absolute_bound=True)}
                   for index, head in enumerate(heads)]
        complete = all(sector["status"] == "certified" for sector in sectors)
        report = {"schema": "NUMERIA.P93V81.PILOT.1", "context": context(analytic, target),
                  "plan_inputs_sha256": _canonical_digest(analytic), "tested_prefixes": sizes,
                  "sectors": sectors, "assembly_seconds": elapsed, "checkpoint": None,
                  "both_pilot_parities_passed": complete, "prime_19_crossing_certified": False}
        if checkpoint_dir is not None:
            report["checkpoint"] = _checkpoint(checkpoint_dir, heads, analytic, target)
        write(out, report)
        print(json.dumps({"target": target, "sector_status": [row["status"] for row in sectors],
                          "assembly_seconds": elapsed}), flush=True)
        return complete


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target", type=int, choices=STAGES, default=400)
    parser.add_argument("--scheme", type=int, choices=(0, 1, 2, 3), default=3)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--checkpoints", type=Path)
    parser.add_argument("--resume", type=Path)
    parser.add_argument("--resume-sha256")
    args = parser.parse_args()
    if bool(args.resume) != bool(args.resume_sha256):
        parser.error("checkpoint resumption requires a trusted expected digest")
    complete = run(args.target, args.scheme, args.out, args.checkpoints,
                   (args.resume, args.resume_sha256) if args.resume else None)
    raise SystemExit(0 if complete else 2)


if __name__ == "__main__":
    main()
