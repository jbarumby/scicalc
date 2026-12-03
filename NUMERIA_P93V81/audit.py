"""Reconstruct the V81 analytic budgets from the pinned V80 archive."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from NUMERIA_P93V79_POST_CLOSURE.next_nineteen import feasibility
from NUMERIA_P93V80.replay import run as replay_spectrum

from .coupling import coupling
from .localization import verify as verify_signed_localization
from .quadrature import quadrature_budget
from .source import ZIP_SHA256, deficit_endpoints, digest, groups, read_source, replay_localization, require


SIGNED_PROOF = Path(__file__).with_name("evidence") / "signed-localization.json.gz"
SIGNED_SHA256 = "40bca68b7b3d8f6696eee8223fb4d86d1972b96682654f7485bfc4aeaec320c2"


def plan(*, scheme=3, full_spectral_replay=False):
    require(type(scheme) is int and scheme in (0, 1, 2, 3), "choose a V80 or V81 localization scheme")
    files, spectral, localization, width = read_source()
    components = groups(files["deficit11.csv"])
    trials = replay_localization(components, localization)
    signed = None
    if full_spectral_replay or scheme == 3:
        with TemporaryDirectory() as name:
            table = Path(name) / "deficit11.csv"
            table.write_bytes(files["deficit11.csv"])
            if full_spectral_replay:
                require(replay_spectrum(table) == spectral, "full rigorous V80 spectral replay")
            if scheme == 3:
                src = Path(name) / "spectral.json"
                src.write_bytes(files["spectral.json"])
                require(digest(SIGNED_PROOF.read_bytes()) == SIGNED_SHA256, "signed localization archive SHA-256")
                signed = verify_signed_localization(table, src, SIGNED_PROOF)
    if scheme == 3:
        require(signed["width_exact"] == str(width) and signed["table_sha256"] == spectral["table_sha256"]
                and signed["spectral_certificate_sha256"] == digest(files["spectral.json"]), "new signed localization input")
        trial = signed["trials"]["adaptive_175"]
        cap = Fraction(71, 40)
        require(Fraction(trial["c_exact"]) < cap and trial["positive_reserve"] is True,
                "adaptive V81 cap must close below 71/40")
        bounds = signed["block_cell_offsets"]
        cells = [row for part in components for row in part]
        require(bounds[0] == 0 and bounds[-1] == len(cells)
                and all(i < j for i, j in zip(bounds, bounds[1:])), "new block coverage")
        components = [cells[i:j] for i, j in zip(bounds, bounds[1:])]
        factors = trial["young_factors_by_block"]
    else:
        cap = Fraction(trials[scheme]["c_exact"])
        factors = localization["trials"][scheme]["young_factors"]
    preflight = feasibility()
    outer = coupling(cap, preflight=preflight)
    require(outer["width_exact"] == str(width) and outer["cut_per_parity"] == 3450
            and (outer["low_frequency_cutoff"], outer["edge_cutoff"]) == (4500, 50_000_000)
            and Fraction(outer["tail_floor_lower_exact"]) > 0,
            "V81 coupling parameters and positive complement")
    backup = coupling(trials[2]["c_exact"], preflight=preflight)
    require(Fraction(backup["tail_floor_lower_exact"]) >= Fraction(localization["tail_floor_exact"]),
            "the original tail reserve must remain guaranteed")
    gl = quadrature_budget(width)
    require(len(factors) == len(components) and all(1 < k <= 32 for k in factors)
            and set(localization["trials"][2]["young_factors"]) == {32},
            "pilot localization cannot be ordered against the V80 fallback")
    endpoints = deficit_endpoints(components, factors)
    record = {
        "schema": "NUMERIA.P93V81.ANALYTIC.1", "v80_archive_sha256": ZIP_SHA256,
        "v80_spectral_evidence_sha256": digest(files["spectral.json"]),
        "v80_table_sha256": spectral["table_sha256"],
        "spectral_coverage_source": "full_same_run_replay" if full_spectral_replay else "authenticated_V80_Arb_replay",
        "spectral_coverage": {name: spectral[name] for name in
                              ("start", "stop", "accepted_omitted", "accepted_listed", "subdivisions", "ordered_leaf_sha256")},
        "localization_trials": trials, "pilot_localization_scheme": scheme,
        "pilot_weighted_head_debit_below_scheme_2": True,
        "signed_young_recipe_sha256": (digest(json.dumps([signed["block_cell_offsets"], factors]).encode())
                                       if signed else None),
        "signed_localization": ({"selected": "adaptive_175", "cap_upper_exact": str(cap),
                                 "certificate_sha256": SIGNED_SHA256, "verified_cap_exact": trial["c_exact"],
                                 "verified_parity_caps": {p: r["c_exact"] for p, r in trial["parities"].items()},
                                 "verified_uniform_32_cap_exact": signed["trials"]["uniform_32"]["c_exact"],
                                 "blocks": len(components), "blocks_using_factor_2": factors.count(2)} if signed else None),
        "weighted_deficit_endpoint_count": len(endpoints),
        "v80_backup_localization_scheme": 2, "coupling": outer, "v80_backup_coupling": backup,
        "quadrature": gl, "analytical_budgets_verified": True,
        "prime_19_crossing_certified": False, "global_riemann_hypothesis_certified": False,
    }
    return record, endpoints


def write(path, record):
    path.write_text(json.dumps(record, indent=2)+"\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scheme", type=int, choices=(0, 1, 2, 3), default=3)
    parser.add_argument("--full-spectrum", action="store_true")
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--out", type=Path)
    output.add_argument("--verify", type=Path)
    args = parser.parse_args()
    record, _ = plan(scheme=args.scheme, full_spectral_replay=args.full_spectrum)
    if args.verify:
        require(record == json.loads(args.verify.read_text()), "analytic report differs from the directed replay")
        print(f"Verified {args.verify}")
    else:
        write(args.out, record)


if __name__ == "__main__":
    main()
