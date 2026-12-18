"""Reaudit the authenticated S30 receipts and sample raw cross entries exactly."""
import argparse
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path
import struct
import sys
from zipfile import ZipFile


S30_RECEIPT = "f711e5799648df08143c8fec082c1b9d15e9617eb1ded76b34eaed86189822f2"
S30_REPLAY = "f2c65963edd4a13778364bf2523b987f46ce93b7bfc45b6900ff9af0c1a94e21"
GEOMETRY_ARCHIVE = "f4c517d515ff20eddaae2881156fa7485cc3b379a50c7afdf26e12b8d3a90738"
J_PINS = (
    "930dbd7cf5a0c14d2783ce0fb6e44d3da83819ae43d9d7474a8cea2484b6031d",
    "11150ab2f47ae0a34be3066a7f6c16529ff86267d4c2ff44fc68d078c274d835",
)
ARCHIVE = "56289bd84623e309b797778d49a8220098b3adcedbaae9fdbe2e794586989454"
MEMBERS = {
    "p0-B.nmrd1.gz": "7215b32b38e6df89472807e822689bd4607d04e7f65bbef9faaa253c61a90997",
    "p0-D.nmrd1.gz": "2c50a52542feff64b671f60701033e2a7901e36f33950a40a449c7c9d92690ad",
    "p1-B.nmrd1.gz": "41dcd4d241aad46ce17ebd868425944116eb84fa922a8be29977de0f0482379e",
    "p1-D.nmrd1.gz": "ac0a7a04fa60f771a61d498374c5b3c836ff180939e4c927e25104489e5a6e10",
}


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def pinned_json(path, digest):
    data = path.read_bytes()
    require(hashlib.sha256(data).hexdigest() == digest, f"different {path.name} bytes")
    return json.loads(data)


def opened_lattice(compressed, rows, columns):
    require(compressed.read(6) == b"NMRD1\0", "NMRD1 magic")
    require(compressed.read(12) == struct.pack(">III", 768, rows, columns), "NMRD1 shape")


def lattice_entry(stream):
    endpoint = stream.read(101)
    require(len(endpoint) == 101 and endpoint[100] <= 100, "endpoint framing")
    length = endpoint[100]
    width = stream.read(length)
    require(len(width) == length and (not width or width[0] != 0), "canonical interval width")
    lower = int.from_bytes(endpoint[:100], "big", signed=True)
    upper = lower + int.from_bytes(width, "big")
    require(-(1 << 799) <= lower <= upper < 1 << 799, "endpoint range")
    return lower, upper


def first_entry(compressed, rows, columns):
    """Read a canonical endpoint pair without materializing a historical matrix."""
    with gzip.GzipFile(fileobj=compressed) as stream:
        opened_lattice(stream, rows, columns)
        return lattice_entry(stream)


def exact_metric(archive_path):
    with archive_path.open("rb") as stream:
        require(hashlib.file_digest(stream, "sha256").hexdigest() == GEOMETRY_ARCHIVE,
                "S27C portable geometry transport")
    reports = []
    with ZipFile(archive_path) as package:
        require(len(package.namelist()) == len(set(package.namelist())), "geometry ZIP uniqueness")
        for parity, pin in enumerate(J_PINS):
            name = f"data/J400/J400-p{parity}.nmrd1.gz"
            with package.open(name) as stream:
                require(hashlib.file_digest(stream, "sha256").hexdigest() == pin, f"member {name}")
            with package.open(name) as stream, gzip.GzipFile(fileobj=stream) as compressed:
                opened_lattice(compressed, 400, 12)
                rows = [[lattice_entry(compressed) for _ in range(12)] for _ in range(400)]
                require(not compressed.read(1), "geometry has trailing bytes")
            lower_diagonal = [0] * 12
            radius = [0] * 12
            for i in range(12):
                lower_diagonal[i] = (1 << 1536) - sum(max(abs(row[i][0]), abs(row[i][1]))**2 for row in rows)
                for j in range(i):
                    lower = upper = 0
                    for row in rows:
                        products = [a*b for a in row[i] for b in row[j]]
                        lower += min(products)
                        upper += max(products)
                    extent = max(abs(lower), abs(upper))
                    radius[i] += extent
                    radius[j] += extent
            floor = min(a-b for a,b in zip(lower_diagonal,radius,strict=True))
            require(0 < floor < 1 << 1536, "strict projected metric floor")
            reports.append({
                "parity": parity,
                "J400_member_sha256": pin,
                "G400_floor_dyadic": [str(floor), -1536],
                "J400_operator_norm_squared_upper_dyadic": [str((1 << 1536) - floor), -1536],
            })
    return reports


def audit(s30, raw, geometry=None):
    record = pinned_json(s30 / "RESULTS_V186S30.json", S30_RECEIPT)
    replay = pinned_json(s30 / "REPLAY.json", S30_REPLAY)
    require(record["N"] == 1000 and record["dimension_per_parity"] == 1012 and
            record["K_dimension"] == 400 and record["far_cut_retained"] == 3600, "S30 geometry")
    for key in ("L2_certified", "L3_certified", "RH_certified", "operator_identity_certified"):
        require(record[key] is False, f"unexpected historical promotion of {key}")
    with raw.open("rb") as stream:
        require(hashlib.file_digest(stream, "sha256").hexdigest() == ARCHIVE, "S27C ZIP bytes")
    samples = []
    with ZipFile(raw) as package:
        names = package.namelist()
        require(len(names) == len(set(names)) and set(MEMBERS) <= set(names), "archive membership")
        for name, pin in MEMBERS.items():
            with package.open(name) as stream:
                require(hashlib.file_digest(stream, "sha256").hexdigest() == pin, f"member {name}")
        for parity in range(2):
            with package.open(f"p{parity}-B.nmrd1.gz") as stream:
                lower, upper = first_entry(stream, 762, 250)
            require(lower > 0 or upper < 0, "zero is included in cross sample")
            receipt = record["both_parities"][parity]
            checked = replay["parities"][parity]
            require(receipt["parity"] == checked["parity"] == parity and
                    receipt["K400_sha256"] == checked["K400_sha256"], "K400 receipt mismatch")
            samples.append({
                "parity": parity,
                "raw_B_row_and_column_zero_based": [0, 0],
                "raw_B_lower_dyadic": [str(lower), -768],
                "raw_B_upper_dyadic": [str(upper), -768],
                "raw_B_sample_excludes_zero": True,
                "raw_B_sample_strict_sign": "+" if lower > 0 else "-",
                "raw_B_sample_width_dyadic": [str(upper - lower), -768],
                "historical_K400_sha256": checked["K400_sha256"],
                "historical_K400_conditional_positive": checked["conditional_positive"],
                "historical_shift_positive": Fraction(receipt["conditional_h_lower_decimal"]) > 0,
            })
    return {
        "schema": "NUMERIA.V186S38.HISTORICAL_BRIDGE_AUDIT.1",
        "source_commit": "8ffa8460c06bce245d6680110699a99ece3f2bf4",
        "raw_archive_sha256": ARCHIVE,
        "raw_members_sha256": MEMBERS,
        "S30_results_sha256": S30_RECEIPT,
        "S30_replay_sha256": S30_REPLAY,
        "cross_samples": samples,
        "historical_nonzero_cross_if_factor_invertible": True,
        "G400_metrics": exact_metric(geometry) if geometry is not None else None,
        "strict_inverse_relaxation_on_nonzero_cross_if_historical_hypotheses_hold": True,
        "pure_polynomial_modes_in_historical_space_per_parity": 1000,
        "target_physical_modes_per_parity": 1050,
        "orthogonal_unseen_directions_dimension_at_least": 38,
        "K400_is_physical_head": False,
        "L2_certified": False,
        "L3_certified": False,
        "RH_certified": False,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--s30", required=True, type=Path)
    p.add_argument("--raw-archive", required=True, type=Path)
    p.add_argument("--geometry-archive", type=Path)
    args = p.parse_args()
    sys.set_int_max_str_digits(0)
    print(json.dumps(audit(args.s30, args.raw_archive, args.geometry_archive), sort_keys=True, indent=2))
