"""Compare the same outward cross-box calculation in Python and FLINT."""

from json import dumps
import random
from resource import getrusage, RUSAGE_SELF
from time import perf_counter

from flint import fmpz_mat

Q = 1 << 800


def direct(r, lo, hi):
    n, p, m = len(r), len(r[0]), len(lo[0])
    interval = []
    for i in range(p):
        row = []
        for j in range(m):
            lower = upper = 0
            for k in range(n):
                a = r[k][i]*lo[k][j]
                b = r[k][i]*hi[k][j]
                lower += min(a,b)
                upper += max(a,b)
            row.append((lower//Q,-((-upper)//Q)))
        interval.append(row)
    return interval


def blocked(r, lo, hi):
    n, p, m = len(r), len(r[0]), len(lo[0])
    center, radius = [], []
    for a,b in zip(lo,hi,strict=True):
        for l,u in zip(a,b,strict=True):
            center.append(l+u)
            radius.append(u-l)
    R = fmpz_mat(r)
    A = fmpz_mat([[abs(x) for x in row] for row in r])
    C = R.transpose()*fmpz_mat(n,m,center)
    E = A.transpose()*fmpz_mat(n,m,radius)
    return [[(int(C[i,j]-E[i,j])//(2*Q),-((-int(C[i,j]+E[i,j]))//(2*Q)))
             for j in range(m)] for i in range(p)]


def benchmark():
    random_bits = random.Random(186)
    n, p, m = 192, 96, 32
    r = [[random_bits.randrange(-Q,Q) for _ in range(p)] for _ in range(n)]
    lo = [[random_bits.randrange(-(1<<768),1<<768) for _ in range(m)] for _ in range(n)]
    hi = [[x+random_bits.randrange(1<<650) for x in row] for row in lo]
    start = perf_counter()
    slow = direct(r,lo,hi)
    middle = perf_counter()
    fast = blocked(r,lo,hi)
    end = perf_counter()
    if slow != fast:
        raise ArithmeticError("blocked computation changed a directed endpoint")
    return {"scope":"synthetic 800/768-bit lattice cross boxes, same mathematical endpoints",
            "dimensions":[n,p,m], "boxes_compared":p*m, "disagreements":0,
            "python_seconds":middle-start,"flint_seconds":end-middle,
            "speedup":(middle-start)/(end-middle), "peak_process_KiB":getrusage(RUSAGE_SELF).ru_maxrss,
            "max_width_lattice":str(max(u-l for row in slow for l,u in row)),
            "widths_identical":True}


if __name__=="__main__":
    print(dumps(benchmark(), indent=2, sort_keys=True))
