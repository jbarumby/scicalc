"""Verify the two prior-session spherical Arb D sums against the V182 original."""

import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from NUMERIA_P93V183.audit import file_hash, reconstruct_partition
from NUMERIA_P93V185B.replay_v182 import MEMBER_SHA, ZIP_SHA, document
from .scheduler import require, unique

WORKERS = (
    "c3e581493efb69130c110037fff88d77bbb7feec1ac3b42d04f4e0f2ba569c04",
    "18b3ba76826bca402fe25c4af236ccf74f594984632858f1ec5b0d2057ca81a7",
)
SOURCE_SHA = "4726b47fb4cbd2f9cf4f725dae150e08939c39696f1bc9ec0c31806abab4924f"
SUPPORT_SHA = "fb2022206e36778769e6e4e3979e296d99f0f834a47fb7d3b103ddd770eab6ba"


def validate(archive, workers):
    expected = reconstruct_partition()["assembled_reported"]
    observed = []
    require(file_hash(archive) == ZIP_SHA, "V182 ZIP")
    with ZipFile(archive) as z:
        name = "final/sum-CD.json.gz"
        require(sha256(z.read(name)).hexdigest() == MEMBER_SHA[name], "V182 sum")
        total = document(z, name)
    for i, path in enumerate(workers):
        require(file_hash(path) == WORKERS[i], "prior checkpoint transport SHA-256")
        with gzip.open(path, "rb") as z:
            h = z.readline().strip()
            data = z.read()
        require(sha256(data).hexdigest().encode() == h, "checkpoint payload checksum")
        record = json.loads(data, object_pairs_hook=unique)
        context = record["context"]
        require(record["schema"] == "NUMERIA.P93V185B.WORKER_ACCUMULATOR.1"
                and context["source_script_sha256"] == SOURCE_SHA
                and context["support_script_sha256"] == SUPPORT_SHA
                and context["precision"] == 768 and context["GL_order"] == 144 and context["jobs"] == 2
                and context["worker"] == i and context["archive_sha256"] == ZIP_SHA
                and record["panels"] == expected[i::2], "checkpoint mathematical context")
        observed.append(record["D"])
    output = []
    for p in (0,1):
        original = total["blocks"][f"{p}_D"]
        subset = 0
        widths = []
        for row in range(50):
            for j in range(50):
                lo, hi = map(int, original[row][j])
                a,b = (sum(int(record[p][row][j][coord]) for record in observed) for coord in range(2))
                require(a <= b, "rounding order")
                subset += int(lo <= a <= b <= hi)
                widths.append(b-a)
        require(subset == 2500, "replay is not entirely contained in V182 D")
        output.append({"parity":p,"contained_entries":subset,
                       "max_DI_width_exact": str(Fraction(max(widths),1<<768))})
    return {"schema":"NUMERIA.P93V186.SPHERICAL_CUMULATIVE_D_CHECK.1",
            "archived_v182_sum_sha256":MEMBER_SHA["final/sum-CD.json.gz"],
            "prior_worker_sha256s":list(WORKERS),"panel_count":248,"GL_nodes":35712,
            "method":"prior-session spherical Arb and rational reciprocal moments; exact lattice replay here",
            "distinct_from_cylindrical_panel_comparison":True,"parities":output,
            "head650_release":False,"RH_certified":False}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--zip", type=Path, required=True)
    p.add_argument("--workers", type=Path, nargs=2, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.write_text(json.dumps(validate(a.zip,a.workers),indent=2,sort_keys=True)+"\n")


if __name__ == "__main__":
    main()
