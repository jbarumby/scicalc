"""Join the six independently replayed GL144 blocks to the historic V182 matrix."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZipFile

from flint import ctx, fmpz_mat

from NUMERIA_P93V183.beta import ANALYTIC, LOCALIZED, historical_beta
from NUMERIA_P93V183.schur import _ball, _identity, _positive_floor, _sym, lattice_matrix
from NUMERIA_P93V185B import checkpoints as historical
from NUMERIA_P93V185B.compare_cross import exact_factor_on_lattice, factor_rows
from NUMERIA_P93V185B.replay_v182 import BETA, EDGE, MEMBER_SHA, ZIP_SHA, ZIP_SIZE, document, file_hash
from NUMERIA_P93V186.compare_routes import checkpoint
from NUMERIA_P93V186.scheduler import atomic_json, read_endpoint, read_json, require, unique


BITS = 768
PANEL_IDS = tuple(range(103, 109))
INPUTS = Path(__file__).with_name("omission-artifacts.json")
REST = Fraction(2, 10**29) + EDGE + BETA
RAW_SHAPES = {"B": 612, "D": 50}


def normalized(mantissa, exponent):
    if not mantissa:
        return 0, 0
    zeros = (mantissa & -mantissa).bit_length()-1
    return mantissa >> zeros, exponent+zeros


def add_dyadics(left, right):
    m, e = left
    n, f = right
    if not m:
        return right
    if not n:
        return left
    shift = min(e, f)
    return normalized((m << (e-shift)) + (n << (f-shift)), shift)


def lattice(pair, bits=BITS, *, upper=False):
    mantissa, exponent = pair
    shift = exponent+bits
    if shift >= 0:
        return mantissa << shift
    divisor = 1 << -shift
    return -((-mantissa)//divisor) if upper else mantissa//divisor


def exact_pair(pair):
    lo, hi = map(read_endpoint, pair)
    l, e = lo
    h, f = hi
    base = min(e, f)
    require(l << (e-base) <= h << (f-base), "reversed exact entry")
    return normalized(*lo), normalized(*hi)


def exact_blocks(record):
    blocks = {}
    for name, height in RAW_SHAPES.items():
        mats = record[name]
        require(len(mats) == 2, "B/D parities")
        for parity, mat in enumerate(mats):
            require(len(mat) == height and all(len(row) == 50 for row in mat), "B/D shape")
            blocks[f"{parity}_{name}"] = [[exact_pair(pair) for pair in row] for row in mat]
    return blocks


def sum_matrix(left, right):
    return [[(add_dyadics(lo, a), add_dyadics(hi, b))
             for (lo, hi), (a, b) in zip(l_row, r_row, strict=True)]
            for l_row, r_row in zip(left, right, strict=True)]


def canonical_digest(block):
    hasher = sha256()
    for row in block:
        for (lo, e), (hi, f) in row:
            hasher.update(f"{lo},{e};{hi},{f}\n".encode())
    return hasher.hexdigest()


def audit_entries(entries):
    """The iterable contains (panel, authenticated checkpoint bytes, expected SHA-256)."""
    grid = historical.grid()
    bands = historical_beta()["bands"]
    visited, hashes, total = set(), {}, None
    require(tuple(LOCALIZED) == PANEL_IDS and not set(ANALYTIC) & set(PANEL_IDS), "omission partition")
    for panel, raw, digest in entries:
        require(type(panel) is int and panel in PANEL_IDS and panel not in visited, "unexpected or duplicate omitted panel")
        record = checkpoint(raw, digest)
        lo, hi, band = grid[panel]
        source = record["context"]
        require(source["panel"] == panel and source["interval"] == [str(lo), str(hi)]
                and source["bits"] == BITS and source["beta_exact"] == bands[band]["beta_exact"]
                and source["rule_source_compatible"] is True and source["backend"] == "cylindrical"
                and record["archive_containment_verified"] is False, "original omission integrand context")
        blocks = exact_blocks(record)
        total = blocks if total is None else {k: sum_matrix(total[k], blocks[k]) for k in total}
        visited.add(panel)
        hashes[str(panel)] = digest
    require(visited == set(PANEL_IDS), "exactly the six omissions are required")
    return total, hashes


def zip_entries(sources, read):
    """Read each transport ZIP once. A local path or a download callback can supply its bytes."""
    for source in sources:
        raw = read(source)
        require(len(raw) == source["zip_bytes"] and sha256(raw).hexdigest() == source["zip_sha256"], "transport pin")
        panel = source["panel"]
        stem = f"panel-{panel:03d}"
        with ZipFile(BytesIO(raw)) as archive:
            names = archive.namelist()
            require(len(names) == len(set(names)), "ambiguous transport members")
            gzip_bytes = archive.read(stem+".json.gz")
            payload_sha = archive.read(stem+".sha256").decode("ascii").strip()
            rule = json.loads(archive.read("GL144-binding.json"), object_pairs_hook=unique)
            require(rule["GL144_source_binding"] is True and rule["rule_document_sha256"] == historical.GL144_PIN,
                    "historical GL144 pin")
            require(payload_sha == source["checkpoint_sha256"], "transport and checkpoint SHA-256 differ")
            yield panel, gzip_bytes, payload_sha


def dyadic_cross(sector, raw):
    """Compute R^T B using signed exact FLINT products on a common dyadic lattice."""
    n, m = len(raw), len(raw[0])
    factor, absolute = exact_factor_on_lattice(sector)
    require(factor.nrows() == n and all(len(row) == m for row in raw), "C_o shape")
    bits = max(0, -min((e for row in raw for pair in row for v, e in pair if v), default=0))
    lower = [lattice(lo, bits) for row in raw for lo, _ in row]
    upper = [lattice(hi, bits) for row in raw for _, hi in row]
    center = factor.transpose()*fmpz_mat(n, m, [a+b for a, b in zip(lower, upper, strict=True)])
    error = absolute.transpose()*fmpz_mat(n, m, [b-a for a, b in zip(lower, upper, strict=True)])
    exp = -bits-801
    return [[(lattice((int(center[i,j]-error[i,j]), exp)),
              lattice((int(center[i,j]+error[i,j]), exp), upper=True)) for j in range(m)] for i in range(n)]


def aligned_diagonal(raw):
    rows = [[(lattice(lo), lattice(hi, upper=True)) for lo, hi in row] for row in raw]
    for i, row in enumerate(rows):
        for j in range(i):
            a,b = row[j]
            c,d = rows[j][i]
            require(max(a,c) <= min(b,d), "independent D entries disjoint under transpose")
            row[j] = rows[j][i] = (max(a,c),min(b,d))
    return rows


def joint_upper(cross, diagonal, scale=10**24):
    require(type(scale) is int and scale > 0, "rational radius scale")
    cs, ds = [[max(abs(l), abs(h)) for l, h in row] for row in cross], [
              [max(abs(l), abs(h)) for l, h in row] for row in diagonal]
    n = len(ds)
    rowmax = max(max(map(sum, cs)), max(sum(ds[j])+sum(row[j] for row in cs) for j in range(n)))
    if not rowmax:
        return Fraction(0), "zero interval", 0
    lo, hi = 0, (rowmax*scale+(1 << BITS)-1) >> BITS
    method, trials = "outward row sum", 0
    with ctx.workprec(BITS):
        c = lattice_matrix(historical.encode_blocks({"C": cross})["C"])
        d = lattice_matrix(historical.encode_blocks({"D": diagonal})["D"])
        gram = _sym(c.transpose()*c)
        identity = _identity(n)
        while hi-lo > 1:
            middle = (lo+hi)//2
            h = _ball(Fraction(middle, scale))
            margins = [_positive_floor(_sym(h*h*identity+sgn*h*d-gram))[0] for sgn in (-1, 1)]
            trials += 1
            if all(b is not None and b > 0 for b in margins):
                hi, method = middle, "directed Schur norm test, both signs"
            else:
                lo = middle
    return Fraction(hi, scale), method, trials


def assemble(historic, exact_raw, factor_path):
    require(historic["schema"] == "NUMERIA.P93V182.CD_SUM.1"
            and historic["source_R_sha256"] == historical.R_PIN
            and historic["coordinates"] == "diag(R,I); C=R^T B; D unchanged"
            and historic["localized_omission_ids_conditional"] == list(PANEL_IDS)
            and historic["analytic_omission_ids_conditional"] == list(ANALYTIC)
            and len(historic["panels"]) == len(set(historic["panels"])) == 248
            and not set(historic["panels"]) & set(PANEL_IDS), "V182 factor, coordinates or possible duplication")
    factor, digest = factor_rows(factor_path)
    require(digest == historical.R_PIN and [x["dimension"] for x in factor] == [612, 612], "historical R identity")
    original = historical.decode_blocks(historic["blocks"])
    increments, bounds = {}, []
    for p in (0, 1):
        c = dyadic_cross(factor[p], exact_raw[f"{p}_B"])
        d = aligned_diagonal(exact_raw[f"{p}_D"])
        increments[f"{p}_C"] = c
        increments[f"{p}_D"] = d
        upper, method, trials = joint_upper(c,d)
        bounds.append({"parity":p, "six_panel_joint_upper_exact":str(upper), "method":method,
                       "rational_trials":trials, "strategy_A_total_debit_exact":str(upper+REST),
                       "strategy_C_total_debit_exact":str(REST)})
    return historical.add_blocks(original, increments), bounds


def receipt(total, hashes):
    return {"schema":"NUMERIA.P93V186F.DIRECT_OMISSION_INCLUSION.1", "panels":list(PANEL_IDS), "GL144_nodes":864,
            "exact_raw_sum_hashes":{k:canonical_digest(total[k]) for k in sorted(total)}, "checkpoints":hashes,
            "lattice_fractional_bits_for_assembly":BITS,
            "conditional_debit_without_six_panels_exact":str(REST), "authenticated_R_used":False,
            "historical_blocks_shifted":False, "analytic_budget_certified":False,
            "head_identity_certified":False, "finite_matrix_even_certified":False,
            "finite_matrix_odd_certified":False, "head650_release":False,
            "crossing_certified":False, "RH_certified":False}


def load_v182(path):
    require(path.stat().st_size == ZIP_SIZE and file_hash(path) == ZIP_SHA, "V182 original archive pin")
    with ZipFile(path) as archive:
        member = "final/sum-CD.json.gz"
        require(sha256(archive.read(member)).hexdigest() == MEMBER_SHA[member], "V182 accumulated C/D pin")
        return document(archive, member)


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--checkpoint-dir", required=True, type=Path)
    cli.add_argument("--out", required=True, type=Path)
    cli.add_argument("--factor", type=Path)
    cli.add_argument("--v182", type=Path)
    cli.add_argument("--matrix-output", type=Path)
    args = cli.parse_args()
    entries = zip_entries(read_json(INPUTS)["artifacts"], lambda row: (
        args.checkpoint_dir / f"v186d-panel-{row['panel']}.zip").read_bytes())
    raw, hashes = audit_entries(entries)
    record = receipt(raw, hashes)
    if args.factor is not None or args.v182 is not None or args.matrix_output is not None:
        require(args.factor is not None and args.v182 is not None, "provide the same original factor and V182 archive")
        matrices, record["parities"] = assemble(load_v182(args.v182), raw, args.factor)
        record["authenticated_R_used"] = record["historical_blocks_shifted"] = True
        if args.matrix_output is not None:
            atomic_json(args.matrix_output, {"blocks":historical.encode_blocks(matrices),
                        "base_sha256":MEMBER_SHA["final/sum-CD.json.gz"], "factor_sha256":historical.R_PIN,
                        "added_panels":list(PANEL_IDS), "fractional_bits":BITS,
                        "head650_release":False, "crossing_certified":False, "RH_certified":False})
    atomic_json(args.out, record)


if __name__ == "__main__":
    main()
