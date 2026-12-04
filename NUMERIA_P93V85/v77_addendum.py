"""Replay the attached V77 addendum against the available public V77 sources."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from shutil import copyfile
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from flint import arb, ctx


ROOT = Path(__file__).resolve().parents[1]
SOURCE = Path(__file__).with_name("evidence") / "v77_addendum_source.zip"
PUBLIC = ROOT / "NUMERIA_P93V79_POST_CLOSURE/evidence/archives/v77-public-constants.zip"
SOURCE_SHA = "32deffe04de7726f3261e2bf643784b93226f3cd2e1ffe3aabfb7bcd75957067"
PUBLIC_SHA = "bd7c2053e128f0d052cb2eb7392acc9be3f80fa4c6e5ea178303b6b7d9069a0b"
SOURCE_MEMBERS = {"ADENDO_V77.md", "SHA256SUMS", "verificacao_v77_corrigida.py",
                  "replay_corrigido.json", "replay_corrigido_O.json"}
PUBLIC_MEMBERS = {"constants.json", "constants-O.json"}
TERMS = ((2, 2), (3, 3), (4, 2), (5, 5), (7, 7), (8, 2), (9, 3), (11, 11), (13, 13), (16, 2))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def read_zip(path, expected_sha, names):
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == expected_sha, f"wrong SHA-256 for {path.name}")
    with ZipFile(BytesIO(raw)) as archive:
        entries = archive.infolist()
        require(len(entries) == len(names) and {entry.filename for entry in entries} == names
                and all(0 < entry.file_size < 16000 for entry in entries),
                f"unexpected ZIP members in {path.name}")
        return {entry.filename: archive.read(entry) for entry in entries}


def verify_manifest(files):
    digests = {name: sha256(data).hexdigest() for name, data in files.items() if name != "SHA256SUMS"}
    rows = {}
    for line in files["SHA256SUMS"].decode("utf-8").splitlines():
        digest, name = line.split()
        require(name not in rows, "duplicate V77 addendum manifest entry")
        rows[name] = digest
    require(rows == digests, "V77 addendum manifest does not match all payloads")
    return dict(sorted(digests.items()))


def analytical_checks():
    """Recalculate C2 in Arb and check the exact constants in the floor argument."""
    omega = 10**7
    threshold = F(139026, 10**7)
    with ctx.workprec(256):
        mass = sum((2 * arb(p).log() / arb(q).sqrt() for q, p in TERMS), arb(0))
        kappa = arb(17).log() / arb(17).sqrt()
        pi_upper = arb(22) / 7
        require(arb.pi() < pi_upper, "22/7 must bound pi")
        eta = arb(8) / 15
        far = (arb(omega) / (2 * pi_upper)).log() - arb(2) / omega**2 - arb(1) / (3 * omega)
        far -= mass + 2 + kappa * (1 + 1 / eta)
        require(far > arb(threshold.numerator) / threshold.denominator, "C2 failed")
        margin = far - arb(threshold.numerator) / threshold.denominator
        require(margin > arb(3471354184) / 10**17, "C2 margin bound failed")

    b = 230000029
    tau = F(1, 16000)
    mu = F(569999999999, 10**12)
    h_max = F(1, 10**18)
    bridge = (1 + tau)**-2
    loss = 2 * b * (1 + 2 * tau**2)
    require(4 * h_max * b < mu / 2, "tail floor at h_max is too small")
    alpha_h = h_max * b
    require(bridge * min(alpha_h, mu / 2) > 0 > alpha_h - h_max * loss,
            "example must distinguish the two hypotheses")
    alpha = F(1, 10**80)
    h = min(h_max, alpha / (2 * loss), mu / (8 * b))
    require(alpha - h * loss >= alpha / 2 and mu - 4 * h * b >= mu / 2,
            "pre-debit floor transfer failed")
    return {
        "c2_correct_threshold_exact": str(threshold),
        "c2_original_threshold_exact": str(F(139026, 10**10)),
        "c2_strict_margin_lower_exact": str(F(3471354184, 10**17)),
        "arb_bits": 256,
        "directional_B": b,
        "directional_tau_exact": str(tau),
        "directional_mu_exact": str(mu),
        "h_max_exact": str(h_max),
        "bridge_exact": str(bridge),
        "maximum_tail_loss_exact": str(4 * h_max * b),
        "head_loss_from_pre_debit_floor_per_h_exact": str(loss),
        "post_debit_example_floor_exact": str(bridge * min(alpha_h, mu / 2)),
        "post_debit_example_repeated_debit_negative": True,
    }


def execute(package, options, *arguments):
    return subprocess.run([sys.executable, *options, *arguments], cwd=package, check=True,
                          capture_output=True)


def replay(source, public):
    with TemporaryDirectory(prefix="numeria-v85-v77-") as temporary:
        directory = Path(temporary)
        package = directory / "public-fixture"
        package.mkdir()
        for name in ("README.md", "directional.py", "test_directional.py"):
            copyfile(ROOT / "NUMERIA_P93V77" / name, package / name)
        copyfile(ROOT / "NUMERIA_P93V76/stability.py", package / "stability.py")
        script = directory / "verificacao_v77_corrigida.py"
        script.write_bytes(source[script.name])
        for suffix, options in (("", []), ("-O", ["-O"])):
            tests = execute(package, options, "test_directional.py")
            require(b"Ran 5 tests in " in tests.stderr, "expected all five public V77 tests")
            constants = execute(package, options, "directional.py").stdout
            name = f"constants{suffix}.json"
            require(constants == public[name], f"public V77 constants differ in mode {suffix!r}")
            (package / name).write_bytes(constants)
            example = execute(package, options, "directional.py", "--width", "1.416606672028109",
                              "--assumed-alpha", "1/" + str(10**80)).stdout
            (package / f"example{suffix}.json").write_bytes(example)
        require((package / "example.json").read_bytes() == (package / "example-O.json").read_bytes(),
                "the regenerated example differs under Python -O")
        manifest = []
        for path in sorted(package.iterdir()):
            if path.is_file():
                manifest.append(f"{sha256(path.read_bytes()).hexdigest()}  {path.name}\n")
        (package / "SHA256SUMS").write_text("".join(manifest), encoding="utf-8")
        reports = []
        for suffix, options in (("", []), ("_O", ["-O"])):
            output = directory / f"replayed{suffix}.json"
            execute(directory, options, str(script), str(package), str(output))
            observed = json.loads(output.read_bytes())
            reference = json.loads(source[f"replay_corrigido{suffix}.json"])
            require(observed["total"] == reference["total"] == 63
                    and observed["falhas"] == reference["falhas"] == 0, "corrected V77 replay failed")
            observed.pop("pacote")
            reference.pop("pacote")
            for report in (observed, reference):
                row = next(row for row in report["checagens"] if row["id"] == "G7")
                require(row["ok"] is True, "fixture or original manifest check failed")
                row.pop("detail")
            require(observed == reference, "corrected V77 replay differs beyond fixture metadata")
            reports.append(observed)
        require(reports[0] == reports[1], "corrected V77 checks differ under Python -O")
    return {"public_tests_passed_per_mode": 5, "corrected_checks_passed_per_mode": 63,
            "public_constants_match_original_public_artifact": True, "example_modes_match": True,
            "matches_attached_replay_excluding_path_and_fixture_manifest_count": True,
            "original_nine_file_standalone_archive_replayed": False,
            "original_independent_review_archive_replayed": False}


def run():
    source = read_zip(SOURCE, SOURCE_SHA, SOURCE_MEMBERS)
    public = read_zip(PUBLIC, PUBLIC_SHA, PUBLIC_MEMBERS)
    require(source["replay_corrigido.json"] == source["replay_corrigido_O.json"],
            "the attached normal and optimized reports differ")
    return {"schema": "NUMERIA.P93V85.V77_ADDENDUM.1", "attachment_sha256": SOURCE_SHA,
            "attachment_payload_sha256": verify_manifest(source), "public_constants_archive_sha256": PUBLIC_SHA,
            "public_constants_artifact_id": 15554510402, "public_v77_run_id": 46774707174,
            "independent_check": analytical_checks(), "replay": replay(source, public),
            "full_directional_gram_certified": False, "crossing_at_19_certified_by_this_addendum": False,
            "global_riemann_hypothesis_certified": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = run()
    if args.verify:
        require(json.loads(args.verify.read_bytes()) == result, "V85 V77 addendum replay differs")
        print(f"Verified {args.verify}")
    else:
        args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
