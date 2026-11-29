"""Transfer verified V.49 prefixes to the V.55 rank-zero head in Loewner order."""

import argparse
from copy import deepcopy
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from NUMERIA_P93V49_DIRECT.direct_budget import run as direct_budget
from NUMERIA_P93V51_CHORDS.local_bounds import run as chord_bounds

from .budget import CUT, ROOT, digest, plan
from .model import _merge_panels
from .scan import write


DEFAULT = Path(__file__).with_name("evidence")/"v49-direct-head"


def _require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def _manifest(directory):
    hashes = {}
    for line in (directory/"SHA256SUMS").read_text().splitlines():
        sha, pos = line.split(maxsplit=1)
        filename = pos.removeprefix("*").removeprefix("./")
        _require(filename not in hashes and Path(filename).name == filename,
                 "unexpected V49 manifest entry")
        _require(sha256((directory/filename).read_bytes()).hexdigest() == sha,
                 f"V49 manifest failed for {filename}")
        hashes[filename] = sha
    _require({"progression.json", "band_bounds.json"} <= hashes.keys(),
             "the manifest must cover the two proof inputs")
    return hashes


def transfer(directory=DEFAULT):
    hashes = _manifest(directory)
    exact_v49 = direct_budget()
    archived = json.loads((directory/"band_bounds.json").read_text())
    _require(archived == exact_v49, "the archived V49 analytic budget did not replay")
    original = next(row for row in exact_v49["candidates"] if row["outer_split"] == CUT)
    common = deepcopy(original)
    last = common["bands"][-1]
    cap = F(last["schur_gram_coefficient_upper"])
    _require(cap > 0 and (last["left"], last["right"]) == (4250, 4500), "unexpected V49 band")
    last["schur_gram_coefficient_upper"] = "0"
    data = plan()
    _require(common == data["outer"], "the shared V49 debits changed")
    chords = chord_bounds(ROOT/"NUMERIA_P93V39"/"deficit_2000000.csv")
    panels = data["common_panels"]+_merge_panels(data, 0)
    checks = []
    for panel, proof in zip(panels, chords["panels"], strict=True):
        _require((panel["left"], panel["right"]) == (proof["left"], proof["right"]),
                 "the frequency partition changed")
        lo, hi = F(proof["lower"]), F(proof["upper"])
        linear, constant = F(panel["linear"]), F(panel["constant"])
        endpoints = [linear*x+constant for x in (lo, hi)]
        _require(min(endpoints) >= 0, "the panel chord must be nonnegative")
        coefficient = F(panel["coefficient"])
        debit = coefficient*max(endpoints)
        _require(coefficient > 0 and debit < cap, "the new panel does not dominate V49")
        checks.append({
            "left": panel["left"], "right": panel["right"],
            "v55_multiplier_upper_exact": str(debit),
            "ratio_upper_exact": str(debit/cap),
        })

    archived_progress = json.loads((directory/"progression.json").read_text())
    _require(archived_progress["outer_split"] == CUT and archived_progress["bits"] == 512
             and archived_progress["order"] == 120, "unexpected V49 matrix parameters")
    prefixes = []
    for row in archived_progress["stages"]:
        match = next((c for c in row["candidates"] if c["inner_split"] == CUT), {})
        if not match.get("certified"):
            break
        _require({s["parity"] for s in match["sectors"]} == {0, 1}
                 and all(s["status"] == "certified" for s in match["sectors"]),
                 "both original sector certificates are required")
        n = row["modes"]
        name = f"stage_{n}.json"
        _require(name in hashes and json.loads((directory/name).read_text()) == row,
                 "stage certificate differs from the progression")
        prefixes.append(n)
    _require(bool(prefixes), "no certified V49 prefix")
    return {
        "schema": "NUMERIA.P93V55.INHERITED_RANK_ZERO.1",
        "scope": "exact Loewner transfer of certified finite V49 compressions",
        "rank": 0, "cut": CUT, "source_run": 46210074493, "source_hashes": hashes,
        "plan_sha256": digest(data), "v49_last_band_multiplier_exact": str(cap),
        "panel_checks": checks, "inherited_prefixes": prefixes,
        "largest_certified_prefix_per_parity": max(prefixes), "crossing_certified": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=DEFAULT)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--out", type=Path)
    output.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = transfer(args.source)
    if args.verify:
        _require(result == json.loads(args.verify.read_text()), "the Loewner replay differed")
        print(f"Verified {args.verify}")
    else:
        write(args.out, result)
        print(result["largest_certified_prefix_per_parity"])


if __name__ == "__main__":
    main()
