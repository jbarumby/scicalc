"""Test two exact reductions of ordinary Young factors, preserving the reserve."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from NUMERIA_P93V87.moment_budget import outer_budget

from .basis import decode, require


HERE = Path(__file__).resolve().parent
BASE = HERE.parent/"NUMERIA_P93V87"


def replay():
    loc = json.loads((BASE/"localization.json").read_bytes())
    outer = json.loads((BASE/"moment_budget.json").read_bytes())
    low = json.loads((HERE/"low_couplings.json").read_bytes())
    reduced = json.loads((HERE/"reduced.json").read_bytes())
    keys = [i for i in range(loc["blocks"]) if i not in loc["exceptional_blocks"]]
    changes = []
    for block in (296, 783):
        i = keys.index(block)
        old = loc["ordinary_young_factors"][i]
        require(old == 32, f"unexpected baseline Young factor in block {block}")
        new = 31
        block_norm = F(max(int(v[i]) for v in loc["ordinary_local_caps_units_2pow50"].values()), 2**50)
        loss = (F(new, new-1)-F(old, old-1))*block_norm
        changes.append({"block": block, "old_young": old, "new_young": new,
                        "unweighted_operator_norm_upper_exact": str(block_norm),
                        "exterior_cap_increase_upper_exact": str(loss)})
    c = F(outer["trials"][-1]["global_exterior_cap_upper_exact"])
    new_c = c+sum(F(change["exterior_cap_increase_upper_exact"]) for change in changes)
    require(new_c < F(49, 25), "ordinary Young candidate must preserve the 1.96 localization cap")
    new_outer = outer_budget(F(outer["width_exact"]), new_c, 12)
    old_schur = decode(low["conditional_outer_schur_debit_upper_dyadic"])
    new_schur = decode(new_outer["outer_schur_norm_debit_upper_dyadic"])
    loss = max(F(0), new_schur-old_schur)
    floors = [F(row["lower_form_test"]["floor_lower_exact"])-loss
              for row in reduced["refined_block_68_density"]]
    require(min(floors) > 0, "Young candidate must preserve reduced positivity with recomputed Schur")
    return {
        "schema": "NUMERIA.P93V89.ORDINARY_YOUNG_TRIAL.1", "changes": changes,
        "baseline_cap_upper_exact": str(c), "trial_cap_upper_exact": str(new_c),
        "alternate_outer_budget": new_outer,
        "refined_reduced_floors_lower_exact": list(map(str, floors)),
        "full_head_loewner_comparison_certified": False, "adopted_for_full_head": False,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    out = cli.add_mutually_exclusive_group(required=True)
    out.add_argument("--verify", type=Path)
    out.add_argument("--out", type=Path)
    opts = cli.parse_args()
    result = replay()
    if opts.verify:
        require(result == json.loads(opts.verify.read_bytes()), "ordinary Young trial differs")
        print(f"Verified {opts.verify}")
    else:
        opts.out.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
