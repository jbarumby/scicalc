"""Replay source authentication and directed metrics for the S30 geometry."""
import argparse
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile


PINS = {
    "S27C": "f4c517d515ff20eddaae2881156fa7485cc3b379a50c7afdf26e12b8d3a90738",
    "S32": "a2e4c9dbb8c273033b0fd992d80fc9d0b8fceb508040497577ee54a594520644",
    "S37": "a083b0aa7712dd3849b4b20d53207a5f6ea23774a33838700ba2298ab72faa49",
    "S38": "473c79b831dd4bdcdd894e48b44a0e37729aff09762c8bab544f4e1f432b61c3",
    "S41": "6daffd7da277e4c3fd194395edfe107ac128e263345ae5dbe342b1e3a3396115",
    "S42": "ac58b24b05f2ea7b6f4ab975228a2a5357c6936704161558352778862c007852",
    "J3600": "86c2424511cb0d462dee7273ed85760255643db13aad1985132ec19009a4806a",
}
J_MEMBER_PIN = "38cf8e9e007a13427b3d0f8173b15a000ee8f0817d8df4225a097889f4691c82"
NODES_PIN = "1733f156e8f2c684d1304e81fc59d3e852f02ccb6236603ae5059121504cdc9a"
GRAM_PIN = "04ed6e3d3e7c5cc0d7b149da798657372130f13bf0ae9b2770ad03152e22e68a"
PREPARED = "NUMERIA_V186S32/sources/v97-prepared.zip"
GRID_BITS = 768
WORK_BITS = 128


def require(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def authenticate(path, key, manifest=True):
    with Path(path).open("rb") as handle:
        require(hashlib.file_digest(handle, "sha256").hexdigest() == PINS[key], f"{key} ZIP SHA-256")
    with ZipFile(path) as archive:
        files = [item.filename for item in archive.infolist() if not item.is_dir()]
        require(len(files) == len(set(files)), f"{key} duplicate ZIP members")
        if not manifest:
            require(files == ["J3600.json"], "J3600 archive membership")
            return {"archive_sha256": PINS[key], "archived_files": len(files)}
        listed = {}
        for line in archive.read("SHA256SUMS").decode("ascii").splitlines():
            summation, _, item = line.partition("  ")
            item = item.removeprefix("./")
            require(item in files and item not in listed, f"{key} manifest membership")
            with archive.open(item) as handle:
                require(hashlib.file_digest(handle, "sha256").hexdigest() == summation, f"{key} {item} SHA-256")
            listed[item] = summation
        require(listed, f"{key} empty manifest")
        return {"archive_sha256": PINS[key], "verified_manifest_members": len(listed),
                "members_only_covered_by_outer_hash": sorted(set(files) - set(listed) - {"SHA256SUMS"})}


def round_dyadic(endpoint, bits, upper):
    mantissa, exponent = map(int, endpoint)
    exponent += bits
    if exponent >= 0:
        return mantissa << exponent
    divisor = 1 << -exponent
    return -((-mantissa) // divisor) if upper else mantissa // divisor


def gram_bound(rows):
    """Exact endpoint sums for J*J in units of 2^(-2*GRID_BITS)."""
    rank = len(rows[0])
    result = [[None] * rank for _ in range(rank)]
    for i in range(rank):
        lower = upper = 0
        for row in rows:
            lo, hi = row[i]
            lower += 0 if lo <= 0 <= hi else min(lo * lo, hi * hi)
            upper += max(lo * lo, hi * hi)
        result[i][i] = lower, upper
        for j in range(i):
            lower = upper = 0
            for row in rows:
                a, b = row[i]
                c, d = row[j]
                products = (a * c, a * d, b * c, b * d)
                lower += min(products)
                upper += max(products)
            result[i][j] = result[j][i] = lower, upper
    return result


def add_bounds(left, right):
    return [[(a + c, b + d) for (a, b), (c, d) in zip(row, other, strict=True)]
            for row, other in zip(left, right, strict=True)]


def positive_bareiss(integer_matrix, shift):
    """Test positivity by fraction-free Sylvester with checked division."""
    order = len(integer_matrix)
    work = [row.copy() for row in integer_matrix]
    for i in range(order):
        work[i][i] -= shift
    divisor = 1
    for k in range(order):
        pivot = work[k][k]
        if pivot <= 0:
            return False
        for i in range(k + 1, order):
            for j in range(k + 1, i + 1):
                quotient, remainder = divmod(pivot * work[i][j] - work[i][k] * work[j][k], divisor)
                require(remainder == 0, "non-exact Bareiss division")
                work[i][j] = quotient
        divisor = pivot
    return True


def metric_floor(gram):
    """Shifted Sylvester proof for I - J*J; error charged by row radius."""
    old_scale = 1 << (2 * GRID_BITS)
    gershgorin_floor = min(old_scale - row[i][1] -
                          sum(max(abs(a), abs(b)) for j, (a, b) in enumerate(row) if i != j)
                          for i, row in enumerate(gram))
    midpoint = []
    errors = []
    divisor = 1 << (2 * GRID_BITS - WORK_BITS)
    for i, row in enumerate(gram):
        middle_row = []
        error_sum = 0
        for j, (lower, upper) in enumerate(row):
            baseline = old_scale if i == j else 0
            low = (baseline - upper) // divisor
            high = -((lower - baseline) // divisor)
            center = (low + high) // 2
            middle_row.append(center)
            error_sum += max(center - low, high - center)
        midpoint.append(middle_row)
        errors.append(error_sum)
    radius = max(errors)
    lo, hi = -1 << WORK_BITS, 2 << WORK_BITS
    require(positive_bareiss(midpoint, lo), "left spectral-search bracket")
    require(not positive_bareiss(midpoint, hi), "right spectral-search bracket")
    while hi - lo > (1 << (WORK_BITS - 40)):
        candidate = (lo + hi) // 2
        if positive_bareiss(midpoint, candidate):
            lo = candidate
        else:
            hi = candidate
    return lo - radius, hi + radius, radius, gershgorin_floor


def dyadic(number, bits):
    return [str(number), -bits]


def audit(paths):
    authentication = {key: authenticate(path, key, manifest=key != "J3600")
                      for key, path in paths.items()}
    with ZipFile(paths["S32"]) as archive_s32, ZipFile(paths["S37"]) as archive_s37:
        prepared = archive_s32.read(PREPARED)
        require(prepared == archive_s37.read(PREPARED), "V97 prepared ZIP identity")
    with ZipFile(io.BytesIO(prepared)) as archive:
        require(set(archive.namelist()) == {"nodes.json", "refined-gram.json"} and
                len(archive.namelist()) == 2, "V97 prepared membership")
        require(digest(archive.read("nodes.json")) == NODES_PIN, "V97 nodes SHA-256")
        require(digest(archive.read("refined-gram.json")) == GRAM_PIN, "V97 refined Gram SHA-256")
    with ZipFile(paths["S42"]) as archive:
        old = json.loads(archive.read("NUMERIA_V186S42/HISTORICAL_GEOMETRY.json"))
    with ZipFile(paths["J3600"]) as archive:
        raw = archive.read("J3600.json")
        require(digest(raw) == J_MEMBER_PIN, "J3600 JSON SHA-256")
        source = json.loads(raw)
    require(source["source_nodes_sha256"] == NODES_PIN and source["gram_sha256"] == GRAM_PIN,
            "J3600 must name the V97 sources")
    require((source["N"], source["dimension"], source["rank"]) == (3600, 3000, 12),
            "J3600 dimensions")
    require(len(source["J"]) == len(old["results"]) == 2, "parities")
    require(old["J3600_zip_sha256"] == PINS["J3600"] and old["J400_zip_sha256"] == PINS["S27C"],
            "S42 geometry provenance")
    parities = []
    for parity, data in enumerate(source["J"]):
        receipt = old["results"][parity]
        require(receipt["parity"] == parity and receipt["J400_contains_J3600"] == 4800 and
                receipt["disjoint"] == 0, "S42 geometry inclusion receipt")
        require(len(data) == 3000 and all(len(row) == 12 for row in data), "J3600 member shape")
        rows = [[(round_dyadic(v[0], GRID_BITS, False), round_dyadic(v[1], GRID_BITS, True))
                 for v in row] for row in data]
        require(all(lo <= hi for row in rows for lo, hi in row), "outward J3600 intervals")
        prefixes = [gram_bound(rows[:400]), gram_bound(rows[400:450]), gram_bound(rows[450:])]
        cumulative = [prefixes[0], add_bounds(prefixes[0], prefixes[1])]
        cumulative.append(add_bounds(cumulative[-1], prefixes[-1]))
        computed = [metric_floor(gram) for gram in cumulative]
        require(dyadic(computed[0][3], 2 * GRID_BITS) == receipt["direct_G400_floor_dyadic"],
                "S42 exact Gershgorin floor must replay")
        require(all(a > 0 for a, _, _, _ in computed), "nonpositive metric")
        band_upper = max(sum(max(abs(lo), abs(hi)) for lo, hi in row) for row in prefixes[1])
        grid = 1 << (2 * GRID_BITS)
        numerator = band_upper * (1 << WORK_BITS)
        denominator = grid * computed[0][0]
        schur_numerator = denominator - numerator
        require(schur_numerator > 0, "nonpositive 1050 metric Schur floor")
        parities.append({
            "parity": parity,
            "S42_contained_entries": receipt["J400_contains_J3600"],
            "metrics": [{"physical_Legendre_cut": cut, "J_rows": cut - 600,
                         "lambda_min_lower": dyadic(lower, WORK_BITS),
                         "lambda_min_upper": dyadic(upper, WORK_BITS),
                         "rounding_and_interval_row_radius": dyadic(radius, WORK_BITS),
                         "Gershgorin_floor": dyadic(gersh, 2 * GRID_BITS)}
                        for cut, (lower, upper, radius, gersh) in zip((1000, 1050, 3600), computed, strict=True)],
            "J_1000_to_1050_norm_squared_upper": dyadic(band_upper, 2 * GRID_BITS),
            "G_1000_to_1050_Schur_floor_rational": [str(schur_numerator), str(denominator)],
            "new_modes_orthogonal_to_S30_minimum_dimension": 38,
        })
    return {"schema": "NUMERIA.V186S43.HISTORICAL_BRIDGE.1",
            "authenticated_inputs": authentication,
            "V97_prepared_sha256": digest(prepared),
            "V97_nodes_sha256": NODES_PIN, "V97_refined_gram_sha256": GRAM_PIN,
            "J3600_member_sha256": J_MEMBER_PIN, "parities": parities,
            "same_geometry_on_S30_prefix_authenticated": True,
            "metric_at_Legendre_cut_1050_certified": True,
            "metric_at_Legendre_cut_3600_certified": True,
            "S30_is_a_conditional_historical_Schur_minorant": True,
            "S30_operator_identity_certified": False,
            "historical_Schur_to_physical_head_1050_certified": False,
            "cap_49_over_25_transfer_to_pure_Legendre_tail_certified": False,
            "L2_certified": False, "L3_certified": False, "RH_certified": False}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in PINS:
        parser.add_argument("--" + key.lower(), required=True, type=Path)
    options = parser.parse_args()
    paths = {key: getattr(options, key.lower()) for key in PINS}
    print(json.dumps(audit(paths), indent=2, sort_keys=True))
