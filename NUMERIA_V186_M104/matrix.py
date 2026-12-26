"""Independent matrix refinement of the M53 estimate."""
import json
import sys
from pathlib import Path
import assembly
import m53
from certify import blocks_positive, need, subset, J, FAR, arb
from flint import ctx, arb_mat
from resolvent import weighted_band
from localize import columns, total_gram

QS = (5, 7, 3, 11, 13, 2, 17, 19)


def absorb(V, Z, c, f, U, total):
    h, r = V.ncols(), Z.ncols()
    need(r == 64 and c > 0 and f > 0, "matrix parameters")
    band = subset(Z, J, FAR)
    W = arb_mat(V.nrows(), h + r)
    for i in range(V.nrows()):
        for j in range(h):
            W[i, j] = V[i, j]
        for j in range(r):
            W[i, h+j] = band[i, j]
    gram, pivot = weighted_band(W, U)

    def block(i, j, n, m):
        return arb_mat(n, m, [gram[i+s, j+t] for s in range(n) for t in range(m)])

    D = block(0, 0, h, h)
    X = block(h, 0, r, h)
    T = absorption_matrix(total - Z.transpose() * Z, c, f)
    return woodbury(D, X, block(h, h, r, r), T), D, pivot, r, c


def absorption_matrix(remainder, c, f):
    need(c > 0 and f > 0, "positive floors")
    r = remainder.ncols()
    penalty = remainder * 2 / f
    for j in range(r):
        penalty[j, j] += c
    return penalty


def woodbury(D, X, gram, penalty):
    B = gram + penalty
    for M in (penalty, B):
        need(blocks_positive(M, arb(0)) is not None, "matrix positivity")
    return D - X.transpose() * B.solve(X)


if __name__ == "__main__":
    ctx.prec = 1536
    original_replay = m53.replay
    def reference(*args):
        with ctx.workprec(1024):
            return original_replay(*args)
    m53.replay = reference
    assembly.H = m53.H = int(sys.argv[1])
    m53.columns = lambda a,p,c,qs: columns(a,p,c,QS,4)
    m53.total_gram = lambda a,p,c,qs: total_gram(a,p,c,QS,4)
    m53.update = absorb
    from refine import refined
    m53.schur = refined
    result = m53.solve(int(sys.argv[2]))
    boxes = result["boxes"]
    # M53's two scalar diagnostics do not describe this matrix update.
    del boxes["exterior_64ths"], boxes["penalty"]
    boxes.update(q=QS, side=4, absorption="matrix")
    result["target_certified"] = all(t["status"] == "pass" for t in result["trials"])
    Path(sys.argv[3]).write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')
    if not result["target_certified"]:
        sys.exit(2)
