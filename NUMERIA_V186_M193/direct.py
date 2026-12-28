"""Independent lower bound with fixed test coefficients and a Gram residual."""

import hashlib
from flint import arb, arb_mat
from certify import need, upper, lower, prefix
from assembly import box
import bridge as b
import recovery as m
from window import H
from variational import quad, dot


def opnorm(matrix):
    need(matrix.nrows() == matrix.ncols(), "row norm")
    return max(
        sum((matrix[i, j].abs_upper() for j in range(matrix.ncols())), arb(0)).upper()
        for i in range(matrix.nrows())
    )


def matrix_hash(A):
    """Exact dyadic proposal, including the shape."""
    h = hashlib.sha256(f"{A.nrows()} {A.ncols()}\n".encode())
    for i in range(A.nrows()):
        for j in range(A.ncols()):
            x = A[i, j]
            need(x.is_exact() and x.is_finite(), "non-dyadic proposal")
            v, e = x.man_exp()
            h.update(f"{int(v):x} {int(e)}\n".encode())
    return h.hexdigest()


def direct_bound(head, data, y):
    """Construct the cost on (x,t,w) before inserting a fixed linear trial map."""
    need(y > 0 and data.f > 0, "exterior")
    k, r, n = m.LIFT, m.R, m.S
    z = H + k
    need(
        data.joint.nrows() == data.joint.ncols() == z + r
        and data.log.ncols() == k
        and data.Z.nrows() == n - H
        and data.C.ncols() == r,
        "Gram shape",
    )
    G = arb_mat(data.joint)
    alpha = (1 + y) / data.f
    beta = (1 + 1 / y) / data.f
    for i in range(z):
        for j in range(z):
            G[i, j] += beta * data.L[i, j]
    for i in range(H):
        G[i, i] += data.err
        for j in range(H):
            G[i, j] += alpha * data.A[i, j]
    for i in range(k):
        for j in range(k):
            G[H + i, H + j] += data.log[i, j]
    for i in range(r):
        for j in range(r):
            G[z + i, z + j] += data.C[i, j] + alpha * data.E[i, j]
        for j in range(H):
            mixed = alpha * data.K[i, j]
            G[z + i, j] -= mixed
            G[j, z + i] -= mixed
    low = m.vcat_columns(data.log, data.Z)
    # Use a midpoint solution only to choose trial coefficients. No inverse
    # or test-metric inequality is used in the verification below.
    metric = b.block(G, H, H, k + r, k + r).mid()
    source = m.vcat_columns(-b.block(G, H, 0, k + r, H), low.transpose()).mid()
    B = metric.solve(source).mid()
    need(all(x.is_finite() for x in B.entries()), "proposal solve")
    residual = metric * B - source
    proposal = dict(
        rows=k + r,
        columns=n,
        digest=matrix_hash(B),
        central_defect_max=upper(max(x.abs_upper() for x in residual.entries())),
    )
    del metric, source, residual
    print("dyadic trial", k + r, n, flush=True)
    # D maps (x,u) to (x,t,w). Complete the low cross in the original
    # functional, and subtract the cost exactly once via D^* G D.
    D = arb_mat(z + r, n)
    for i in range(H):
        D[i, i] = 1
    for i in range(k + r):
        for j in range(n):
            D[H + i, j] = B[i, j]
    U = low * B
    del B
    N = b.stack(head, data.V, data.W) - D.transpose() * (G * D)
    for i in range(n - H):
        for j in range(n):
            N[H + i, j] += U[i, j]
            N[j, H + i] += U[i, j]
    return N, proposal


def negative(N, index):
    # Prefix selected by an unsuccessful proposal. Only a directed
    # Rayleigh quotient on the entire original N establishes a sign.
    n = N.nrows()
    if index:
        A = prefix(N, index).mid()
        u = (-A.solve(b.block(N, 0, index, index, 1).mid())).mid().entries()
    else:
        u = []
    scale = arb((1, 384))
    ints = (
        [int((x * scale).floor().unique_fmpz()) for x in u]
        + [2**384]
        + [0] * (n - index - 1)
    )
    v = arb_mat(n, 1, ints)
    q = quad(N, v) / dot(v, v)
    need(q < 0, "no certified negative direction")
    return dict(
        status="negative_minorant",
        index=index,
        vector=list(map(str, ints)),
        rayleigh=box(q),
    )


def gram_test(N, delta, chunk=24, *, reserve=None):
    """Propose L in reverse order, accept only via a full residual on N."""
    n = N.nrows()
    need(delta > 0 and n == N.ncols(), "shift")
    order = list(reversed(range(n)))
    A = arb_mat(n, n, [N[i, j].mid() for i in order for j in order])
    for i in range(n):
        A[i, i] -= 2 * delta
    L = arb_mat(n, n)
    blocks = []
    for start in range(0, n, chunk):
        left = n - start
        k = min(left, chunk)
        for j in range(k):
            s = A[j, j] - sum((L[start + j, start + t] ** 2 for t in range(j)), arb(0))
            if not s > 0:
                rev = arb_mat(n, n, [N[i, h] for i in order for h in order])
                result = negative(rev, start + j)
                result["vector"].reverse()
                result["index"] = order[start + j]
                return result
            root = s.sqrt().mid()
            L[start + j, start + j] = root
            for i in range(j + 1, left):
                y = A[i, j] - sum(
                    (
                        L[start + i, start + t] * L[start + j, start + t]
                        for t in range(j)
                    ),
                    arb(0),
                )
                L[start + i, start + j] = (y / root).mid()
        blocks.append(
            dict(
                start=start,
                count=k,
                minimum=lower(min(L[i, i] for i in range(start, start + k))),
            )
        )
        if left > k:
            Z = b.block(L, start + k, start, left - k, k)
            A = (b.block(A, k, k, left - k, left - k) - Z * Z.transpose()).mid()
    # Undo the row permutation and recompute *all* residual entries.
    D = arb_mat(n, n, [L[i, j] for i in order for j in range(n)])
    del L
    error = N - D * D.transpose()
    for i in range(n):
        error[i, i] -= 2 * delta
    eta = opnorm(error)
    need(eta < delta, "Gram residual exceeds shift")
    return dict(
        status="positive",
        physical_floor=lower(min(delta, b.reserve() if reserve is None else reserve)),
        shift=lower(delta),
        gram_error=upper(eta),
        factor_digest=matrix_hash(D),
        blocks=blocks,
    )
