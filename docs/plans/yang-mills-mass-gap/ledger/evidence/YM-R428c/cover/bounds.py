"""L4d. Adapted from L2c. Outward-rounded eigenvalue ratio certificates for complete Wilson time."""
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
    check(len(row) == 181, "row format")
    temporal, *row = row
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
    print(temporal, t, d, cap, rank, numerical, omitted, path, ungrouped, r0, r1,
          u0, u1, A, E, T, left, right, no_ret, plain)


if __name__ == "__main__":
    for line in Path(sys.argv[1]).read_text().splitlines():
        evaluate(list(map(int, line.split())), 32)
