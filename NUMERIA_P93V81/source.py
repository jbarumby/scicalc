"""Authenticate V80 and replay the stored exact weighted Schur inequalities."""

import csv
from fractions import Fraction
from hashlib import sha256
from io import BytesIO, StringIO
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from NUMERIA_P93V79_POST_CLOSURE.next_nineteen import feasibility
from NUMERIA_P93V80.localize import PI, S, ceil, kernel


ZIP_SHA256 = "5a45ff1be89567ece130f14d2549f7627f8d4f04675adb043b9b8efb458da798"
TABLE_SHA256 = "431bdf6d880352ecb4e715ff30b74e165934d67069f80163a756e7a314bfb549"
PARTITION_SHA256 = "a0191becdde7243e87412cda52c808920e8286e4f3921001bc583f704940ed75"
MEMBERS = {"SHA256SUMS", "deficit11.csv", "localization.json", "proposal.log", "spectral.json"}
SOURCE = Path(__file__).with_name("evidence") / "v80" / "source.zip"


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def digest(raw):
    return sha256(raw).hexdigest()


def read_source(path=SOURCE):
    raw = path.read_bytes()
    require(len(raw) == 241615 and digest(raw) == ZIP_SHA256, "V80 transport SHA-256")
    with ZipFile(BytesIO(raw)) as archive:
        require(len(archive.namelist()) == len(MEMBERS) and set(archive.namelist()) == MEMBERS,
                "unexpected archive members")
        contents = {name: archive.read(name) for name in MEMBERS}
    manifest = {}
    for line in contents["SHA256SUMS"].decode("ascii").splitlines():
        value, name = line.split()
        name = name.removeprefix("./")
        require(name not in manifest, "duplicate manifest entry")
        manifest[name] = value
    require(set(manifest) == MEMBERS - {"SHA256SUMS"}
            and all(digest(contents[k]) == v for k, v in manifest.items()), "V80 internal manifest")
    require(manifest["deficit11.csv"] == TABLE_SHA256, "V80 table SHA-256")
    spectral = json.loads(contents["spectral.json"])
    localization = json.loads(contents["localization.json"])
    width = Fraction(feasibility()["trial_half_width_exact"])
    require(spectral["schema"] == "NUMERIA.P93V80.ELEVEN_TERM_REPLAY.1"
            and spectral["status"] == "certified" and spectral["bits"] == 128
            and (spectral["start"], spectral["stop"]) == (4500, 6_000_000)
            and spectral["prime_powers"] == [2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17]
            and (spectral["accepted_listed"], spectral["accepted_omitted"], spectral["subdivisions"])
            == (21_624, 3_907_341, 908_794)
            and spectral["ordered_leaf_sha256"] == PARTITION_SHA256
            and localization["schema"] == "NUMERIA.P93V80.LOCALIZATION.1"
            and localization["width_exact"] == str(width)
            and spectral["table_sha256"] == localization["table_sha256"] == TABLE_SHA256,
            "V80 width, coverage or proof binding")
    return contents, spectral, localization, width


def groups(raw_csv):
    reader = csv.reader(StringIO(raw_csv.decode("ascii")))
    require(next(reader) == ["left16", "right16", "deficit_micro"], "V80 CSV header")
    parts, current, last = [], [], 4500*16
    for row in reader:
        left, right, deficit = map(int, row)
        require(last <= left < right == left+1 <= 6_000_000*16 and 0 < deficit < 2**32,
                "V80 CSV row order, size or weight")
        if current and left != last:
            parts.append(current)
            current = []
        current.append((left, right, deficit))
        last = right
    if current:
        parts.append(current)
    require(len(parts) == 2868 and sum(map(len, parts)) == 21624, "V80 component geometry")
    return parts


def replay_localization(parts, archived):
    geometry = [(component[0][0], component[-1][1], sum(row[2] for row in component))
                for component in parts]
    block = kernel(geometry)
    checked = []
    for scheme, trial in enumerate(archived["trials"]):
        weights = trial["weights"]
        factors = [(14 if mass >= 16_000_000 else 2) if scheme == 0
                   else (32 if mass >= 16_000_000 else 4) if scheme == 1 else 32
                   for _, _, mass in geometry]
        masses = [ceil(Fraction(m*k*S, 16_000_000*(k-1))) for (_, _, m), k in zip(geometry, factors, strict=True)]
        require(trial["scheme"] == scheme and len(weights) == len(parts) and min(weights) > 0
                and all(type(w) is int for w in weights) and trial["young_factors"] == factors
                and trial["mass_upper_units"] == masses, "V80 weight or component rule differs")
        vector = np.array([m*w for m, w in zip(masses, weights, strict=True)], dtype=object)
        cap = Fraction(0)
        for i in range(0, len(parts), 128):
            sums = block(i, min(i+128, len(parts))).astype(object) @ vector
            cap = max(cap, *(Fraction(int(v), S*S*weights[j])/PI for j, v in enumerate(sums, i)))
        require(cap == Fraction(trial["c_exact"]), "V80 exact Schur inequality replay differs")
        checked.append({"scheme": scheme, "c_exact": str(cap)})
    require(len(checked) == 3 and min(Fraction(row["c_exact"]) for row in checked) == Fraction(archived["c_exact"])
            and archived["best_scheme"] == 2, "V80 fallback cap selection")
    return checked


def deficit_endpoints(parts, factors):
    weights = {}
    for rows, k in zip(parts, factors, strict=True):
        require(type(k) is int and k > 1, "invalid Young multiplier")
        for left, right, deficit in rows:
            weights[left] = weights.get(left, 0) - k*deficit
            weights[right] = weights.get(right, 0) + k*deficit
    return [(Fraction(t, 16), Fraction(w, 1_000_000)) for t, w in sorted(weights.items()) if w]
