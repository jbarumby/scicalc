"""Compare a V186 CI panel with the exact original grouped C/D archive."""

from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path, PurePosixPath
from zipfile import ZipFile

from flint import arb, arb_mat, ctx

from NUMERIA_P93V185B import checkpoints as old
from NUMERIA_P93V185B.compare_cross import factor_rows, matrix
from NUMERIA_P93V186.compare_routes import checkpoint, compare_block
from NUMERIA_P93V186.scheduler import GL144_SHA, atomic_json, file_hash, read_json, require

from .include_omissions import aligned_diagonal, dyadic_cross, exact_blocks


HERE = Path(__file__).resolve().parent
INVENTORY = HERE.parent/"NUMERIA_P93V186/historical-groups.json"
PILOT = HERE/"run-49048256822-audit.json"


def group(raw, panel, start, *, shapes=old.SHAPES):
    payload = old.read_gzip(raw)
    lo, hi, band = old.grid()[panel]
    require(payload["panel"] == panel and payload["start"] == start and payload["stop"] == start+24,
            "historical panel or node-group identity")
    require(payload["schema"] == old.GROUP_SCHEMA and payload["source_R_sha256"] == old.R_PIN
            and payload["band"] == band and tuple(map(Fraction,payload["interval"])) == (lo,hi)
            and payload["head650_release"] is False, "group rule, coordinate or factor context")
    rows = payload["parities"]
    require([row["parity"] for row in rows] == [0,1], "historical parity order")
    blocks = old.decode_blocks({f"{item['parity']}_{name}":item[name]
                                for item in rows for name in ("C","D")}, shapes)
    for row in rows:
        p = row["parity"]
        for name in ("C","D"):
            require(Fraction(row[name+"_width"]) == Fraction(old.width(blocks[f"{p}_{name}"]),old.SCALE),
                    "historical group endpoint width differs")
    return blocks


def archive_panel(path, panel):
    volumes = [record for record in read_json(INVENTORY)["volumes"] if panel in record["panels"]]
    require(len(volumes) == 1 and file_hash(path) == volumes[0]["archive_sha256"], "exact historical volume SHA-256")
    total, pins = None, []
    with ZipFile(path) as archive:
        members = old.check_volume_manifest(archive)
        by_basename = {PurePosixPath(k).name:v for k,v in members.items()}
        require(len(by_basename) == len(members), "ambiguous manifest member names")
        groups = [record for record in volumes[0]["groups"] if record["panel"] == panel]
        require([record["start"] for record in groups] == list(old.STARTS), "all 144 GL nodes under reflected grouping")
        for expected in groups:
            info, digest = by_basename[expected["name"]]
            if "ledger_group_sha256" in expected:
                require(digest == expected["ledger_group_sha256"], "principal group digest mismatch")
            addition = group(archive.read(info),panel,expected["start"])
            total = addition if total is None else old.add_blocks(total,addition)
            pins.append({"name":expected["name"],"sha256":digest})
    return total,pins,volumes[0]["archive_sha256"]


def dyadics(matrix):
    return [[[[str(lo),-768],[str(hi),-768]] for lo,hi in row] for row in matrix]


def arb_endpoints(a):
    def exact(x):
        m,e = x.man_exp()
        return [str(m),int(e)]
    return [[[exact(a[i,j].lower()), exact(a[i,j].upper())] for j in range(a.ncols())]
            for i in range(a.nrows())]


def report_block(new, archived, height):
    r = compare_block(new,dyadics(archived),height)
    r["independent_inside_historical"] = r.pop("cylindrical_inside_spherical")
    r["historical_inside_independent"] = r.pop("spherical_inside_cylindrical")
    r["max_width_independent_exact"] = r.pop("max_width_cylindrical_exact")
    r["max_width_historical_exact"] = r.pop("max_width_spherical_exact")
    return r


def compare(panel, raw_path, archive_path, factor_path):
    choices = [row for batch in read_json(PILOT)["batches"] for row in batch["panels"] if row["panel"] == panel]
    require(len(choices) == 1, "CI panel identity not in authenticated ledger")
    raw = checkpoint(raw_path.read_bytes(),choices[0]["sha256"])
    source = raw["context"]
    require(source["panel"] == panel and source["bits"] == 768 and source["source_rule_sha256"] == GL144_SHA,
            "raw panel rule context")
    archive,pins,volume_hash = archive_panel(archive_path,panel)
    factor,r_digest = factor_rows(factor_path)  # no candidate mode here
    blocks = exact_blocks(raw)
    results = {}
    with ctx.workprec(768):
        for p in (0,1):
            c = dyadic_cross(factor[p],blocks[f"{p}_B"])
            d = aligned_diagonal(blocks[f"{p}_D"])
            def ball(cell):
                (a,e),(z,f) = cell
                return arb((a,e)).union(arb((z,f)))
            direct_c = matrix(factor[p]).transpose()*arb_mat([[ball(cell) for cell in row] for row in blocks[f"{p}_B"]])
            results[str(p)] = {"C_integer":report_block(dyadics(c),archive[f"{p}_C"],612),
                               "C_arb":report_block(arb_endpoints(direct_c),archive[f"{p}_C"],612),
                               "D":report_block(dyadics(d),archive[f"{p}_D"],50)}
    return {"schema":"NUMERIA.P93V186F.C_D_PANEL.1", "panel":panel,"raw_panel_sha256":choices[0]["sha256"],
            "original_volume_sha256":volume_hash,"original_factor_sha256":r_digest,"original_groups":pins,
            "results":results,"all_boxes_overlap":not any(v["disjoint_indices"] for row in results.values() for v in row.values()),
            "head650_release":False,"crossing_certified":False,"RH_certified":False}


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--panel",type=int,required=True)
    p.add_argument("--raw-panel",type=Path,required=True)
    p.add_argument("--volume",type=Path,required=True)
    p.add_argument("--factor",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a = p.parse_args()
    atomic_json(a.out,compare(a.panel,a.raw_panel,a.volume,a.factor))


if __name__ == "__main__":
    main()
