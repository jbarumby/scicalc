"""Authenticate the V97 prepared and final archives and replay their scalar links.

The verifier reads each matrix in a gzip stream to check its shape. It
neither extracts nor evaluates the interval matrices.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import gzip
from hashlib import file_digest, sha256
import json
from math import comb, factorial
from pathlib import Path
import re
from zipfile import ZipFile


SOURCE = "f0be347e9bf33ce37e1e094308253d61df189557"
RUN = 47713210317
ARTIFACTS = {
    "prepared": (16018465470, 113217795, "4c2ee26a2e82351d3d849eb42c9dfad0dae14d64b5d448c37e1a4504f49da937"),
    "final": (16022617125, 212472516, "453d0897c288ac3334a16170a809686534b6d1c24ed341cf5a0b367a3c9b9cc4"),
}
PREPARED = {
    "nodes.json": "1733f156e8f2c684d1304e81fc59d3e852f02ccb6236603ae5059121504cdc9a",
    "prepared.json.gz": "1f29c3325414be649e88c8eec36b45cab442a7b1a3124b9163827d99af1e4f82",
    "refined-gram.json": "04ed6e3d3e7c5cc0d7b149da798657372130f13bf0ae9b2770ad03152e22e68a",
    "release.json": "749cb304a7398eb1268c6d59ce3b2facb641d57b8de166e513739175e8686a80",
    "replay.log": "af94a4b8472ef7ca10a4f2faee44326cf4ee880dd075e2c627adbaed8c3e36ee",
}
FINAL = {
    "joint.json.gz": "79305a3f26ce86e22ea7debce0942b078908d32819b4b0d6a875dd914bdc9ec4",
    "ordinary.json.gz": "da0a3cb31df83652f385f457b1d1b87dab83211b2bd1ec206da152b01f011de5",
}
BETA = "6b3d0923571b9fd66031ce918b121e1adbf7fa426d139fd3f5fad145f2cf3adf"
CHUNK = 1 << 20
META_CAP = 16 * CHUNK
DIM = 612
BRACKETS = re.compile(rb"[\[\]]")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def unique(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, f"duplicate JSON field: {key}")
        result[key] = value
    return result


def decode(data):
    return json.loads(data, object_pairs_hook=unique)


def check_transport(path, pin):
    identity, size, checksum = pin
    with path.open("rb") as stream:
        require(stream.seek(0, 2) == size, f"artifact {identity} length")
        stream.seek(0)
        require(file_digest(stream, "sha256").hexdigest() == checksum, f"artifact {identity} SHA-256")


def member_hashes(archive, expected):
    names = archive.namelist()
    require(len(names) == len(expected) and set(names) == set(expected), "unexpected or duplicate ZIP names")
    records = {}
    for name in sorted(expected):
        with archive.open(name) as stream:
            records[name] = file_digest(stream, "sha256").hexdigest()
    return records


def check_manifest(archive, hashes):
    manifest = {}
    for line in archive.read("SHA256SUMS").decode("ascii").splitlines():
        match = re.fullmatch(r"([a-f0-9]{64})  (.+)", line)
        require(match is not None, "malformed final manifest")
        path = match[2].removeprefix("./")
        require(path not in manifest, "duplicate final manifest member")
        manifest[path] = match[1]
    require(manifest == {n: digest for n, digest in hashes.items() if n != "SHA256SUMS"},
            "final manifest coverage")
    return manifest


def skip_matrix_array(stream, pending, matrix_depth):
    """Count the rows and columns of fixed-layout, digest-pinned JSON arrays."""
    depth = 0
    shapes = []
    rows = columns = 0
    while True:
        for bracket in BRACKETS.finditer(pending):
            if bracket.group() == b"[":
                depth += 1
                require(depth <= matrix_depth + 3, "unexpected interval array depth")
                if depth == matrix_depth:
                    rows = 0
                elif depth == matrix_depth + 1:
                    rows += 1
                    columns = 0
                elif depth == matrix_depth + 2:
                    columns += 1
            else:
                if depth == matrix_depth + 1:
                    require(columns == DIM, "unexpected matrix column count")
                elif depth == matrix_depth:
                    require(rows == DIM, "unexpected matrix row count")
                    shapes.append([rows, DIM])
                depth -= 1
                if depth == 0:
                    return shapes, pending[bracket.end():]
        pending = stream.read(CHUNK)
        require(pending, "truncated matrix array")


def read_metadata(archive, member, matrix_key, *, pair=False):
    result = bytearray()
    marker = json.dumps(matrix_key).encode() + b":["
    occurrences = 0
    with archive.open(member) as raw, gzip.GzipFile(fileobj=raw) as stream:
        pending = stream.read(CHUNK)
        while pending:
            pos = pending.find(marker)
            if pos >= 0:
                cut = pos + len(marker) - 1
                result.extend(pending[:cut])
                shapes, pending = skip_matrix_array(stream, pending[cut:], 2 if pair else 1)
                require(len(shapes) == (2 if pair else 1), "wrong number of matrices")
                result.extend(json.dumps(shapes if pair else shapes[0]).encode())
                occurrences += 1
                if not pending:
                    pending = stream.read(CHUNK)
            else:
                following = stream.read(CHUNK)
                if not following:
                    result.extend(pending)
                    break
                cut = max(0, len(pending) - len(marker) + 1)
                result.extend(pending[:cut])
                pending = pending[cut:] + following
            require(len(result) <= META_CAP, "selected metadata exceeds size limit")
    require(occurrences == (1 if pair else 2), f"missing matrix records in {member}")
    return decode(result)


def scalar_budget(beta_path, prepared, ordinary):
    beta_data = beta_path.read_bytes()
    require(sha256(beta_data).hexdigest() == BETA, "V129 beta source pin")
    records = decode(beta_data)["coefficients"]
    require([row["j"] for row in records] == list(range(7)), "ordinary beta band identities")
    betas = [Fraction(row["beta_exact_fraction"]) for row in records]
    require(min(betas) > 0, "nonpositive beta")
    mass = Fraction(prepared["ordinary_mass_exact"])
    require(mass == Fraction(ordinary["mass_exact"]) > 0, "ordinary exact mass binding")
    width_upper = Fraction(196, 125)
    gl24 = mass*(2*width_upper/Fraction(157, 50))*(2*width_upper/16)**48/(factorial(48)*49*comb(48, 24)**2)
    gl144 = Fraction(16*(16*100 + (4500-16)*10**41), 3*4**288)
    errors = {"ordinary": gl24, "regular": gl144, "directional": gl144*max(betas)}
    require(all(value == Fraction(prepared[kind + "_operator_error_exact"]) for kind, value in errors.items()),
            "independent rational GL error check")
    return mass, {name: str(value) for name, value in errors.items()}


def audit(prepared_path, final_path, beta_path):
    check_transport(prepared_path, ARTIFACTS["prepared"])
    check_transport(final_path, ARTIFACTS["final"])
    with ZipFile(prepared_path) as prepared_archive, ZipFile(final_path) as final_archive:
        prepared_hashes = member_hashes(prepared_archive, PREPARED)
        require(prepared_hashes == PREPARED, "prepared members")
        final_hashes = member_hashes(final_archive, set(FINAL) | {"SHA256SUMS", "replay.log"})
        require(all(final_hashes[n] == h for n, h in FINAL.items()), "final matrix members")
        final_manifest = check_manifest(final_archive, final_hashes)
        release = decode(prepared_archive.read("release.json"))
        nodes = decode(prepared_archive.read("nodes.json"))
        gram = decode(prepared_archive.read("refined-gram.json"))
        prepared = read_metadata(prepared_archive, "prepared.json.gz", "head_before_ordinary")
        head = read_metadata(final_archive, "joint.json.gz", "head_lower_intervals")
        ordinary = read_metadata(final_archive, "ordinary.json.gz", "parities", pair=True)

    require(prepared["schema"] == "NUMERIA.P93V97.PREPARED.1" and head["schema"] == "NUMERIA.P93V97.PILOT600.1"
            and all((d["modes"], d["rank"], d["bits"]) == (600, 12, 768) for d in (prepared, head)),
            "V97 head identity")
    require(release == {"release": True, "prepared_sha256": prepared_hashes["prepared.json.gz"],
                        "gram_sha256": prepared_hashes["refined-gram.json"], "nodes_sha256": prepared_hashes["nodes.json"]}
            and head["prepared_sha256"] == ordinary["prepared_sha256"] == release["prepared_sha256"]
            and head["ordinary_sha256"] == final_hashes["ordinary.json.gz"]
            and prepared["gram_sha256"] == release["gram_sha256"] and prepared["nodes_sha256"] == release["nodes_sha256"]
            and prepared["release_ordinary_shards"] is True and head["pilot600_certified"] is True,
            "released preparation, projector and final ordinary linkage")
    require(head["crossing_certified"] is False and head["global_riemann_hypothesis_certified"] is False,
            "unexpected physical release flag")
    require(Fraction(prepared["width_exact"]) == Fraction(nodes["width_exact"]) == Fraction(gram["width_exact"])
            and nodes["nodes"] == prepared["nodes"] == gram["nodes_per_block"] == 128
            and nodes["ordinary_GL"] == prepared["ordinary_order"] == 24 and prepared["regular_order"] == 144
            and gram["moment_degree"] == 3 and len(nodes["blocks"]) == len(gram["blocks"]) == 3
            and nodes["bits"] == gram["bits"] == 768, "Q600 geometry")
    require([p["parity"] for p in prepared["parities"]] == [0, 1] == [p["parity"] for p in head["parities"]]
            and [p["head_before_ordinary"] for p in prepared["parities"]] == ordinary["parities"]
            == [p["head_lower_intervals"] for p in head["parities"]] == [[DIM, DIM], [DIM, DIM]], "parity geometry")
    shards = ordinary["shard_sha256"]
    require(len(shards) == len(set(shards)) == 24 and all(re.fullmatch(r"[a-f0-9]{64}", h) for h in shards),
            "ordinary shard references")
    require(all([r["legendre_modes"] for r in p["prefixes"]] == [400, 450, 500, 550, 600]
                and all(r["certified"] is True and r["joint_congruence"]["status"] == "certified"
                        and r["residual_schur"]["status"] == "certified" for r in p["prefixes"]) for p in head["parities"]),
            "historical V97 head prefix results")
    mass, errors = scalar_budget(beta_path, prepared, ordinary)
    return {
        "schema": "NUMERIA.P93V186S44.V97_ARCHIVE_BINDING.1",
        "source_commit": SOURCE, "source_run": RUN,
        "artifacts": {name: {"id": pin[0], "bytes": pin[1], "sha256": pin[2]} for name, pin in ARTIFACTS.items()},
        "prepared_members_sha256": prepared_hashes, "final_members_sha256": final_hashes,
        "final_manifest_entries_checked": len(final_manifest),
        "source_width_exact": prepared["width_exact"], "Q600_nodes_per_block": 128,
        "Q600_moment_rank": 12, "Q600_bits": 768, "Q600_blocks": len(nodes["blocks"]),
        "projector_member_identity_verified": True,
        "matrix_streamed_shapes": {k: [[DIM, DIM], [DIM, DIM]] for k in ("before_ordinary", "ordinary", "final")},
        "matrix_intervals_counted": 6*DIM**2, "matrices_extracted_or_evaluated": False,
        "ordinary_shard_sha256": shards, "ordinary_mass_exact": str(mass),
        "ordinary_prior_mass_matrix_sha256": ordinary["reused_v96_ordinary_sha256"],
        "GL_errors_rationally_recomputed": True, "GL_errors_exact": errors, "beta_source_sha256": BETA,
        "gamma_and_localized_head_loewner_reproved": False,
        "loss_before_ordinary_by_parity_dyadic": [p["loss_before_ordinary_upper_dyadic"] for p in prepared["parities"]],
        "exceptional_error_by_parity_dyadic": [p["exceptional_error_upper_dyadic"] for p in prepared["parities"]],
        "same_G_Loewner_bridge_to_S30_verified": False, "S30_operator_identity_certified": False,
        "L2_certified": False, "L3_certified": False, "RH_certified": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepared", type=Path, required=True)
    parser.add_argument("--final", type=Path, required=True)
    parser.add_argument("--beta", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = audit(args.prepared, args.final, args.beta)
    args.output.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
