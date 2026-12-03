"""Check that both pilot attestations match the adopted analytic recipe."""

import json
from fractions import Fraction
from pathlib import Path

from .pilot import _canonical_digest, context
from .source import digest, require


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "evidence" / "pilot-local.json"
REPORT_SHA = "a42ab235add07ceea29e5b8cae5947850fa7d38f68fbc9760e9dd506b9f230fb"
ACTIONS_REPORT = ROOT / "evidence" / "pilot-actions.json"
ACTIONS_PROVENANCE = ROOT / "evidence" / "pilot-actions-provenance.json"
PORTABLE_REPLAY_FIELDS = ("certificate_sha256", "verified_cap_exact", "verified_parity_caps",
                          "verified_uniform_32_cap_exact")


def verify():
    raw = REPORT.read_bytes()
    require(digest(raw) == REPORT_SHA, "local pilot report SHA-256")
    report = json.loads(raw)
    analytic = json.loads((ROOT / "analytic.json").read_bytes())
    actions_raw = ACTIONS_REPORT.read_bytes()
    actions = json.loads(actions_raw)
    provenance = json.loads(ACTIONS_PROVENANCE.read_bytes())
    require(digest(actions_raw) == provenance["evidence_artifact"]["pilots_json_sha256"]
            and actions["checkpoint"]["data_sha256"] == provenance["checkpoint_artifact"]["data_sha256"]
            and actions["checkpoint"]["context"] == actions["context"] == context(analytic, 400)
            and actions["plan_inputs_sha256"] == _canonical_digest(analytic)
            and actions["tested_prefixes"] == report["tested_prefixes"]
            and actions["both_pilot_parities_passed"] is True
            and actions["prime_19_crossing_certified"] is False
            and actions["sectors"] == report["sectors"], "independent pilot replay or checkpoint differs")
    # The local run proposed and verified the weights directly. Portable
    # replay adds provenance fields without changing the numerical recipe.
    for field in PORTABLE_REPLAY_FIELDS:
        analytic["signed_localization"].pop(field)
    local_context = report["context"]
    require(_canonical_digest(analytic) == report["plan_inputs_sha256"] and local_context["scheme"] == 3
            and local_context["modes"] == 400 and local_context["bits"] == 512
            and local_context["width_exact"] == analytic["coupling"]["width_exact"]
            and report["tested_prefixes"] == [200, 400] and report["both_pilot_parities_passed"] is True
            and report["prime_19_crossing_certified"] is False and report["checkpoint"] is None,
            "local pilot and published analytic recipe differ")
    require([row["parity"] for row in report["sectors"]] == [0, 1], "pilot parities")
    floors = {}
    for row in report["sectors"]:
        require(row["status"] == "certified" and [p["size"] for p in row["prefixes"]] == [200, 400],
                "both pilot prefixes must be certified")
        for prefix in row["prefixes"]:
            mantissa, exponent = prefix["absolute_margin_lower_dyadic"]
            floor = Fraction(int(mantissa))*Fraction(2)**int(exponent)
            require(prefix["certified"] is True and floor > 0, "local pilot directed floor")
            floors.setdefault(prefix["size"], {})[row["parity"]] = [mantissa, exponent]
    return floors


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
