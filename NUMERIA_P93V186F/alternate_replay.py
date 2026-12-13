"""Reassemble from B/D in new coordinates without using the historic R or C."""

from argparse import ArgumentParser
from fractions import Fraction
import gzip
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZipFile

from flint import arb, arb_mat, ctx

from NUMERIA_P93V183.assembly import GEOMETRY_SHA, GRAM_SHA, RESPONSES, RESPONSES_SHA, historical_scalar_report, metric, metric_report
from NUMERIA_P93V183.audit import reconstruct_partition
from NUMERIA_P93V183.schur import _ball, _dyadic, _identity, _positive_floor, _sym, lattice_matrix
from NUMERIA_P93V185B.physical import V97_ARCHIVE_SHA, V97_JOINT_SHA, V97_FLOORS, _exact_dyadic
from NUMERIA_P93V186.reference_diagonal import SOURCE_SHA, SUPPORT_SHA, WORKERS, validate
from NUMERIA_P93V186.scheduler import atomic_json, read_json, require, unique

from .include_omissions import INPUTS, REST, audit_entries, aligned_diagonal, dyadic_cross, exact_blocks, joint_upper, sum_matrix, zip_entries
from .schur import dyadic_proposal, positivity


FRAC_BITS = 768
FACTOR_BITS = 800
PREPARED_MEMBER_SHA = "1f29c3325414be649e88c8eec36b45cab442a7b1a3124b9163827d99af1e4f82"
ORDINARY_SHA = "da0a3cb31df83652f385f457b1d1b87dab83211b2bd1ec206da152b01f011de5"
SOURCE_NODES_SHA = "1733f156e8f2c684d1304e81fc59d3e852f02ccb6236603ae5059121504cdc9a"
PRIOR_THETA = (Fraction(7947,8000), Fraction(993551,1000000))
OLD_DEBIT = Fraction(1,10**8)+Fraction(1,10**11)+Fraction(1,10**214)


def v97_heads(raw):
    require(sha256(raw).hexdigest() == V97_ARCHIVE_SHA, "authentic original V97 archive required")
    with ZipFile(BytesIO(raw)) as archive:
        require(len(archive.namelist()) == len(set(archive.namelist())), "ambiguous V97 archive members")
        body = archive.read("joint.json.gz")
        require(sha256(body).hexdigest() == V97_JOINT_SHA, "V97 joint member pin")
        with gzip.GzipFile(fileobj=BytesIO(body)) as zipped:
            record = json.load(zipped, object_pairs_hook=unique)
    require(record["schema"] == "NUMERIA.P93V97.PILOT600.1" and record["modes"] == 600 and record["rank"] == 12
            and record["bits"] == FRAC_BITS and record["pilot600_certified"] is True
            and record["ordinary_sha256"] == ORDINARY_SHA and record["prepared_sha256"] == PREPARED_MEMBER_SHA,
            "full unextended V97 head context")
    require([case["parity"] for case in record["parities"]] == [0,1], "head parities")
    return [case["head_lower_intervals"] for case in record["parities"]]


def matrix(head):
    n = len(head)
    require(n == 612 and all(len(row) == n for row in head), "complete V97 head required")
    def interval(pair):
        lo, hi = [arb((int(m), int(e))) for m, e in pair]
        require(lo <= hi, "reversed head interval")
        return lo.union(hi)
    return _sym(arb_mat(n, n, [interval(pair) for row in head for pair in row]))


def block(a, rows, cols):
    return arb_mat(len(rows), len(cols), [a[i,j] for i in rows for j in cols])


def block_cholesky(a, block_size=32, *, midpoint=False):
    """Work on certified intervals or use their midpoints to propose a factor."""
    n = a.nrows()
    require(n > 0 and a.ncols() == n and block_size > 0, "Cholesky block dimensions")
    head = _sym(a)
    factor, pivots = arb_mat(n,n), []
    for start in range(0,n,block_size):
        stop = min(start+block_size,n)
        current, remaining = range(start,stop), range(stop,n)
        piece = block(head,current,current)
        if midpoint:
            piece = piece.mid()
        size = len(current)
        found = arb_mat(size,size)
        for i in range(size):
            for j in range(i+1):
                x = piece[i,j]-sum((found[i,k]*found[j,k] for k in range(j)),arb(0))
                if i == j:
                    require(x > 0, f"first unresolved block Cholesky pivot {start+i}")
                    pivots.append(x.lower())
                    found[i,j] = x.sqrt()
                else:
                    found[i,j] = x/found[j,j]
        if midpoint:
            found = found.mid()
        for i in current:
            for j in current:
                factor[i,j] = found[i-start,j-start]
        if not remaining:
            continue
        panel = found.solve(block(head,current,remaining)).transpose()
        if midpoint:
            panel = panel.mid()
        for i in remaining:
            for j in current:
                factor[i,j] = panel[i-stop,j-start]
        trailing = _sym(block(head,remaining,remaining)-panel*panel.transpose())
        if midpoint:
            trailing = trailing.mid()
        for i in remaining:
            for j in remaining:
                head[i,j] = trailing[i-stop,j-stop]
    return factor, min(pivots)


def freeze_factor(a):
    lower, _ = block_cholesky(a, midpoint=True)
    proposal = lower.transpose().inv()
    n = a.nrows()
    scale = 1 << FACTOR_BITS
    values, matrix_entries = [], []
    for i in range(n):
        matrix_entries.extend([arb(0)]*i)
        for j in range(i,n):
            man,e = map(int,proposal[i,j].mid().man_exp())
            rounded = round(Fraction(man)*Fraction(2)**(e+FACTOR_BITS))
            require(i != j or rounded > 0, "invertible exact triangular proposal")
            values.append([str(rounded),-FACTOR_BITS])
            matrix_entries.append(arb((rounded,-FACTOR_BITS)))
    square_norm = Fraction(sum(int(m)**2 for m,_ in values),scale**2)
    require(square_norm < 10**114, "new factor must fit original edge and analytic omission cap")
    return arb_mat(n,n,matrix_entries), {"dimension":n,"R_upper_triangular_exact_dyadic":values}, square_norm


def raw_sweep(archive, paths):
    validate(archive, paths)  # authenticate both checksums, geometry and D containment
    out = None
    expected = reconstruct_partition()["assembled_reported"]
    for i, path in enumerate(paths):
        with gzip.open(path,"rb") as stream:
            payload_sha = stream.readline().strip()
            body = stream.read()
        require(sha256(body).hexdigest().encode() == payload_sha, "worker digest")
        record = json.loads(body, object_pairs_hook=unique)
        c = record["context"]
        require(c["source_script_sha256"] == SOURCE_SHA and c["support_script_sha256"] == SUPPORT_SHA
                and c["gram_sha256"] == GRAM_SHA and c["J_response_sha256"] == RESPONSES_SHA
                and c["geometry_sha256"] == GEOMETRY_SHA and c["nodes_sha256"] == SOURCE_NODES_SHA
                and c["mixed"] is True and c["reciprocal_order"] == 64
                and record["panels"] == expected[i::2], "authenticated worker matrix geometry")
        blocks = {}
        for name in ("B", "D"):
            blocks[name] = []
            for sector in record[name]:
                blocks[name].append([[[[lo, -FRAC_BITS], [hi, -FRAC_BITS]] for lo, hi in row]
                                     for row in sector])
        blocks = exact_blocks(blocks)
        if out is None:
            out = blocks
        else:
            out = {name:sum_matrix(out[name],blocks[name]) for name in blocks}
    return out


def encode(witness):
    return json.dumps(witness,sort_keys=True,separators=(",",":"),allow_nan=False).encode()


def upper_shift(head, head_metric, cross, d, gram, nu, h, *, debit, positive_head=False, witness_out=None):
    # Use the exact metric on the upper block. The trace bound supplies b for
    # the residual remainder without interval inversion of the full family.
    eye = _identity(head.nrows())
    lower = positivity(head, allow_ldl=False).decisive_lower
    require(lower > 0, "new coordinate leading Gershgorin")
    b = lower-_ball(h*nu+debit)
    require(b > 0, "shifted head not certified by the trace floor")
    l = _sym(head-_ball(h)*head_metric-_ball(debit)*eye)
    w = dyadic_proposal(l.mid().solve(cross.mid()),700)
    x = arb_mat(w)
    lx = l*x
    residue = cross-lx
    term = x.transpose()*cross
    tail = d-_ball(h)*gram-_ball(debit)*_identity(d.nrows())
    s = _sym(tail-term-term.transpose()+x.transpose()*lx-(residue.transpose()*residue)/b)
    floor, method = _positive_floor(s)
    result = {"physical_shift_exact":str(h),"debit_exact":str(debit),
              "shifted_head_floor_dyadic":_dyadic(b.lower()),"Schur_positive":floor is not None and floor>0,
              "Schur_floor_lower_dyadic":_dyadic(floor) if floor is not None else None,
              "Schur_method":method,"solution_sha256":sha256(encode(str(w))).hexdigest()}
    if positive_head and result["Schur_positive"]:
        _, pivot = block_cholesky(l)
        from .schur import interval_ldl
        ld = interval_ldl(s)
        require(ld.certified, "residual Schur LDL inconclusive")
        result["head_Cholesky_min_pivot_lower_dyadic"] = _dyadic(pivot)
        result["Schur_LDL_min_pivot_lower_dyadic"] = _dyadic(ld.decisive_lower)
    if witness_out is not None:
        result["witness_file_sha256"] = witness_out({"schema":"NUMERIA.P93V186F.DYADIC_RESIDUAL_WITNESS.1",
            "shift_exact":str(h), "fractional_bits":700, "shape":[w.nrows(),w.ncols()],
            "solution_exact":[[str(w[i,j]) for j in range(w.ncols())] for i in range(w.nrows())]})
    return result


def calculate(heads, base, local, witness_out=None):
    scalars = historical_scalar_report(metric_report())["sectors"]
    j_rows = read_json(RESPONSES)["geometry"]
    sectors = []
    with ctx.workprec(FRAC_BITS):
        for p in (0,1):
            a = matrix(heads[p])
            r, witness, nu = freeze_factor(a)
            head = _sym(r.transpose()*(a*r))
            head_metric = _sym(r.transpose()*r)
            g, _, _ = metric(lattice_matrix(j_rows[p]["J_intervals_lattice"]))
            coef = _ball(Fraction(scalars[p]["scalar_coefficient_if_same_operator_exact"]))
            c_base = dyadic_cross(witness,base[f"{p}_B"])
            c_local = dyadic_cross(witness,local[f"{p}_B"])
            d_base = aligned_diagonal(base[f"{p}_D"])
            d_local = aligned_diagonal(local[f"{p}_D"])
            c0, c1 = lattice_matrix(c_base), lattice_matrix(c_local)
            d0, d1 = _sym(lattice_matrix(d_base)+coef*g), lattice_matrix(d_local)
            cap, method, trials = joint_upper(c_local,d_local)
            previous_h = PRIOR_THETA[p]*_exact_dyadic(V97_FLOORS[p])
            h = previous_h
            prior = upper_shift(head,head_metric,c0,d0,g,nu,h,debit=OLD_DEBIT)
            strategy_a = upper_shift(head,head_metric,c0,d0,g,nu,h,debit=REST+cap)
            # T = cap * A_R. This leaves D_o and its sign in the lower block.
            old_lower = positivity(head,allow_ldl=False).decisive_lower
            require(old_lower > 0 and cap > 0, "Young head parameter")
            b_tail = _sym(d0+d1-(c1.transpose()*c1)/(_ball(cap)*old_lower))
            b_head = head-_ball(cap)*head
            strategy_b = upper_shift(b_head,head_metric,c0,b_tail,g,nu,h,debit=REST)
            residual_writer = None if witness_out is None else lambda obj: witness_out(p,"X",obj)
            strategy_c = upper_shift(head,head_metric,c0+c1,d0+d1,g,nu,h,debit=REST,positive_head=True,
                                     witness_out=residual_writer)
            sectors.append({"parity":p,"new_R_norm_squared_upper_exact":str(nu),
                            "new_R_witness_sha256":sha256(encode(witness)).hexdigest(),
                            "six_panel_joint_upper_exact":str(cap),"six_panel_norm_method":method,"six_panel_norm_trials":trials,
                            "previous_budget":prior,"strategy_A_scalar":strategy_a,
                            "strategy_B_matrix_young":strategy_b,"strategy_C_direct":strategy_c})
            if witness_out is not None:
                sectors[-1]["factor_witness_file_sha256"] = witness_out(p,"R",witness)
    return {"schema":"NUMERIA.P93V186F.INDEPENDENT_COORDINATES.1","old_V97_joint_sha256":V97_JOINT_SHA,
            "worker_sha256":list(WORKERS),"GL144_nodal_panels":254,"parities":sectors,
            "historical_R_used":False,"historical_C_used":False,
            "conditional_on_same_V97_operator_and_analytic_budget":True,
            "head650_release":False,"crossing_certified":False,"RH_certified":False}


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--v97-final",type=Path,required=True)
    cli.add_argument("--v182",type=Path,required=True)
    cli.add_argument("--workers",type=Path,nargs=2,required=True)
    cli.add_argument("--checkpoint-dir",type=Path,required=True)
    cli.add_argument("--out",type=Path,required=True)
    cli.add_argument("--witness-dir",type=Path)
    args = cli.parse_args()
    heads = v97_heads(args.v97_final.read_bytes())
    base = raw_sweep(args.v182,args.workers)
    entries = zip_entries(read_json(INPUTS)["artifacts"],lambda row: (
        args.checkpoint_dir/f"v186d-panel-{row['panel']}.zip").read_bytes())
    local, _ = audit_entries(entries)
    def write_witness(parity,name,record):
        args.witness_dir.mkdir(parents=True,exist_ok=True)
        path = args.witness_dir/f"parity-{parity}-{name}.json.gz"
        compressed = gzip.compress(encode(record),compresslevel=3,mtime=0)
        temporary = path.with_suffix(".part")
        temporary.write_bytes(compressed)
        temporary.replace(path)
        return sha256(compressed).hexdigest()
    atomic_json(args.out,calculate(heads,base,local,write_witness if args.witness_dir else None))


if __name__ == "__main__":
    main()
