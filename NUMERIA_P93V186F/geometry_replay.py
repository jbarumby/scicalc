"""Bind the new complement Gram calculation to the preparation of the V97 head."""

from argparse import ArgumentParser
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from flint import arb, arb_mat, ctx

from NUMERIA_P93V183.assembly import metric
from NUMERIA_P93V185B import recompute_increment as source
from NUMERIA_P93V186.actions_transport import PREPARED_ID, PREPARED_MEMBERS, PREPARED_SHA, PREPARED_SIZE
from NUMERIA_P93V186.scheduler import atomic_json, file_hash, require

from .alternate_replay import PREPARED_MEMBER_SHA, V97_JOINT_SHA


BASIS_FILES = {
    "NUMERIA_P93V95A/nodes.py": "038d997a2972213583a4e23d87ecef2e9ba18111b5376806e2023c4048f5ab6c",
    "NUMERIA_P93V88/gram.py": "b727aaa71889add3c8681674fbb5ca506b6270eaae9fa0d1e2d2cd31776f63a6",
    "NUMERIA_P93V87/provenance.py": "04e683152447a689e50e63d00c78f88c1e9401bc73156abbd8d7400bb0539b49",
    "NUMERIA_P93V87/refine.json": "e85c972e489dd993264a6f49a8afb2e2757d9d185b137d3d9e85d37732cbf0b8",
    "NUMERIA_P93V87/evidence/v86-table.zip": "2e117f8bd71205c6a3d875497f34465630034f918aa5a7031ca0de5a97185553",
}


def verify_basis_sources():
    for name,digest in BASIS_FILES.items():
        require(file_hash(source.ROOT/name) == digest, f"historical basis source digest: {name}")


def replay(raw):
    require(len(raw) == PREPARED_SIZE and sha256(raw).hexdigest() == PREPARED_SHA, "original V97 preparation ZIP")
    verify_basis_sources()
    with TemporaryDirectory(prefix="numeria-geometry-") as directory:
        prepared = Path(directory)
        with ZipFile(BytesIO(raw)) as bundle:
            require(set(bundle.namelist()) == {"prepared.json.gz","release.json","refined-gram.json","nodes.json","replay.log"}
                    and len(bundle.namelist()) == 5, "ambiguous V97 preparation ZIP members")
            release = source.parse(bundle.read("release.json"))
            require(release["release"] is True and release["prepared_sha256"] == PREPARED_MEMBER_SHA
                    and release["gram_sha256"] == source.GRAM_SHA and release["nodes_sha256"] == source.NODES_SHA
                    and sha256(bundle.read("prepared.json.gz")).hexdigest() == PREPARED_MEMBER_SHA,
                    "same V97 preparation member as bound to the recovered joint head")
            for name,pin in PREPARED_MEMBERS.items():
                member = bundle.read(name)
                require(sha256(member).hexdigest() == pin, "prepared basis member digest")
                (prepared/name).write_bytes(member)
        with ctx.workprec(source.BITS):
            a,points,w,errors,inverse,geometry = source.basis_records(prepared)
            _,_,fresh,stats = source.samples(source.ball(a),points,w,errors,inverse,geometry)
            result = []
            for entry,j,ref in zip(stats,fresh,geometry,strict=True):
                archive = arb_mat([[source.lattice(cell) for cell in row] for row in ref["J_intervals_lattice"]])
                pairs = list(zip(j.entries(),archive.entries(),strict=True))
                require(len(pairs) == 600 and all(x.overlaps(y) for x,y in pairs), "independent J enclosure mismatch")
                both = arb_mat(50,12,[x.intersection(y) for x,y in pairs])
                _,g_floor,_ = metric(both)
                require(g_floor > arb(24)/25, "jointly enclosed G does not preserve its floor")
                result.append({**entry,"fresh_inside_V126_J":sum(y.contains(x) for x,y in pairs),
                               "V126_J_inside_fresh":sum(x.contains(y) for x,y in pairs),
                               "G_lower_from_intersection_dyadic":source.dyadic(g_floor)})
    return {"schema":"NUMERIA.P93V186F.PREPARED_GEOMETRY.1","arb_bits":source.BITS,
            "prepared_artifact_id":PREPARED_ID,"prepared_archive_sha256":PREPARED_SHA,
            "prepared_head_member_sha256":PREPARED_MEMBER_SHA,"V97_head_joint_sha256":V97_JOINT_SHA,
            "verified_preparation_members":PREPARED_MEMBERS,"V126_responses_sha256":source.J_SHA,
            "reported_original_V116_geometry_sha256":source.GEO_SHA,"original_V116_geometry_bytes_used":False,
            "J_source_atoms":len(points),"parities":result,"head_identity_certified":False,
            "head650_release":False,"crossing_certified":False,"RH_certified":False}


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--prepared-zip",type=Path,required=True)
    cli.add_argument("--out",type=Path,required=True)
    args = cli.parse_args()
    atomic_json(args.out,replay(args.prepared_zip.read_bytes()))


if __name__ == "__main__":
    main()
