"""L2c. Adapted from L1b. Outward-rounded eigenvalue ratio certificates for complete Wilson time."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from primary import H, C, Q, K, check, BETAS


CUT = {24: (200, 270, 25000), 28: (270, 380, 30000), 32: (400, 560, 40000)}


def up(x, y):
    return -((-x)//y)


def urad(x, y=1):
    check(x >= 0 and y > 0, "square-root arguments")
    a = isqrt(x//y)
    return a+int(a*a*y < x)


@lru_cache(None)
def tails(t):
    tau = BETAS[t]*6
    z = [tau**k/factorial(k) for k in range(202)]
    U = sum(z[:201])+z[201]/(1-tau/202)
    p = F(1)
    T = [H]
    for v in z[:2*K+2]:
        p -= v/U
        T.append((H*p).__ceil__())
    check(0 < T[-1] <= T[1] < H, "tail interval")
    return T, (tau**2*T[K+1]/2).__ceil__()


def charge(terms, bsum, scale, t, radius):
    c, h, _ = CUT[radius]
    T, end = tails(t)
    m = [0]
    for k, f in enumerate(terms[1:], 1):
        correction = urad((c*k+h)**2*bsum, Q*Q)
        m.append(min(H, urad(f, Q*Q*scale)+correction+2))
    v = 0
    for i, x in enumerate(m):
        v += x*x*T[2*i+2]
        v += 2*x*sum(y*T[i+j+2] for j, y in enumerate(m[:i]))
    return up(v, H**2)+end


def evaluate(row, radius):
    check(len(row) == 180, "row format")
    t, d, cap, rank, bsum, y, frob = row[:7]
    r0 = max(row[7:12])
    a, p, q, f, o, r = row[12:18]
    F0, O0 = row[18:99], row[99:]
    check(F0[0] == O0[0] == 0 and all(m <= n <= 48*m for m, n in zip(F0, O0)),
          "shell statistic")
    numerical = urad(CUT[radius][2]**2*bsum, Q**2)+4
    omitted = up(y, H)
    path = charge(O0, bsum, 48, t, radius)
    ungrouped = charge(F0, bsum, 1, t, radius)
    diag = f+o+4*r
    delta = urad(H*H*((a-diag)**2+6*(p+q)**2))
    A = (H*(a+diag)-delta)//(2*C)
    E = H*(f+o-2*r)//C
    T = H*(f-o)//C
    check(r0 > 0 and r0 >= max(A, E, T) and H*a >= C*max(E, T), "Ritz ordering")
    lower = [max(0, x) for x in (A, E, E, T, T, T)]
    r1 = max(lower)
    w = sum(x*x for x in lower)
    u0 = urad(H*H*frob-w*C*C, C*C)
    u1 = urad(H*H*frob-(w+r0*r0-r1*r1)*C*C, C*C)
    check(u0 >= r0 and u1 >= r1 and 0 < path <= ungrouped, "ordered intervals")

    def bounds(e):
        err = numerical+e
        low = H*max(0, r1-err)//(u0+err+omitted)
        high = H if r0 <= err else min(H, up(H*(u1+err+omitted), r0-err))
        check(0 <= low <= high <= H, "ratio")
        return low, high

    left, right = bounds(path)
    no_ret = bounds(0)[1]
    plain = bounds(ungrouped)[1]
    check(no_ret <= right <= plain, "monotone allowances")
    print(t, d, cap, rank, numerical, omitted, path, ungrouped, r0, r1,
          u0, u1, A, E, T, left, right, no_ret, plain)


def read_paired(kind):
    data = Path(kind+".txt").read_bytes()
    check(data == Path("other-"+kind+".txt").read_bytes(), "two readers "+kind)
    rows = [list(map(int, line.split())) for line in data.decode().splitlines()]
    check([r[:3] for r in rows] ==
          [[t, d, j] for t in range(10) for d in range(8, 21, 2) for j in range(2, 6)],
          "key coverage")
    print("matched", kind, len(rows), "rows")
    return rows


def report():
    table = read_paired("bounds")
    def key(x):
        return (x[16], x[3], x[1], x[2])
    def display(x):
        # Only display is rounded here. Decisions use all H digits.
        return f"{x//H}.{x%H:030d}"
    for i, beta in enumerate(BETAS):
        rows = [x for x in table if x[0] == i]
        best = min(rows, key=key)
        left = max(x[15] for x in rows)
        check(left <= best[16], "all-spin intervals intersect")
        print("beta", beta, "best d J N", *best[1:4], "intersection",
              display(left), display(best[16]), "nominal", display(best[17]),
              "ungrouped", display(best[18]))
        print("  numerical, exterior, path, raw path", *(display(x) for x in best[4:8]))
        print("  min upper by cap", *(display(min(x[16] for x in rows if x[2] == j))
                                       for j in range(2, 6)))
    for cut in (1, 2, 4):
        fail = [tuple(a[:3]) for a in table if cut*a[16] >= H]
        false = [tuple(a[:3]) for a in table if cut*a[17] < H <= cut*a[16]]
        gain = [tuple(a[:3]) for a in table if cut*a[16] < H <= cut*a[18]]
        print("gate", cut, "pass", len(table)-len(fail), "miss", len(fail),
              "path ablation changes", len(false), "grouping gains", len(gain))
        print("  path ablation", false)
        print("  grouping", gain)


if __name__ == "__main__":
    if sys.argv[1] == "stats":
        radius = int(sys.argv[2])
        now = read_paired("statistics")
        before = Path(sys.argv[3]).read_text().splitlines()
        check(len(now) == len(before), "baseline size")
        stop = 18 if radius == 24 else 6
        for record, line in zip(now, before):
            check(len(record) == 180 and record[:stop] == list(map(int, line.split()[:stop])),
                  ("baseline match", record[:3]))
            for k in range(81):
                if record[1]+4*(k+1) <= radius:
                    check(record[18+k] == record[99+k] == 0, "locality before path reduction")
        print("matched leading statistics", stop, "R", radius)
    elif sys.argv[1] == "bounds":
        for line in Path("statistics.txt").read_text().splitlines():
            evaluate(list(map(int, line.split())), int(sys.argv[2]))
    else:
        check(sys.argv[1] == "report", "mode")
        report()
