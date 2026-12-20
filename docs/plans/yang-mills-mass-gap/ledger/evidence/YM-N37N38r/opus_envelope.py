#!/usr/bin/env python3
"""Independent exact reader: SU(2) K4 trivalent-graph envelope bound (exact Fractions)."""
import sys
from fractions import Fraction
from math import factorial, comb, floor
from itertools import combinations, product

EDGES = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
LENGTH = [1 if 0 in e else 2 for e in EDGES]          # radial=1, rim=2
assert LENGTH == [1, 1, 1, 2, 2, 2]
VERT_EDGES = [[i for i, e in enumerate(EDGES) if v in e] for v in range(4)]
assert all(len(ve) == 3 for ve in VERT_EDGES)

NMAX = 7
NCHAR = 12
KTERMS = 16
SCALE = 10 ** 14
BETA_STR = ["0", "0.1", "0.5", "1", "1.5", "2", "2.3898"]
BETAS = [Fraction(0), Fraction(1, 10), Fraction(1, 2), Fraction(1),
         Fraction(3, 2), Fraction(2), Fraction(11949, 5000)]
assert all(Fraction(s) == b for s, b in zip(BETA_STR, BETAS))
STRIDES = [1, 2, 4, 8, 16, 32, 64, 128, 256]


def ceil_to(q, digits):
    q = Fraction(q)
    d = 10 ** digits
    return Fraction(-((-q.numerator * d) // q.denominator), d)


def floor_to(q, digits):
    q = Fraction(q)
    d = 10 ** digits
    return Fraction((q.numerator * d) // q.denominator, d)


def fmt(q, digits=9):
    n = q * 10 ** digits
    assert n.denominator == 1
    n = n.numerator
    sign = "-" if n < 0 else ""
    n = abs(n)
    return f"{sign}{n // 10 ** digits}.{n % 10 ** digits:0{digits}d}"


def z_bounds(x, n):
    """Bounds on z_n(x)=sum_k x^(2k+n)/(k!(k+n+1)!): terms k=0..16 plus geometric tail."""
    x = Fraction(x)
    lo = sum(x ** (2 * k + n) / (factorial(k) * factorial(k + n + 1))
             for k in range(KTERMS + 1))
    K = KTERMS + 1
    first = x ** (2 * K + n) / (factorial(K) * factorial(K + n + 1))
    r = x * x / ((K + 1) * (K + n + 2))               # x^2/[18(19+n)]
    assert 0 <= r < 1 and 1 - r > 0
    up = lo + first / (1 - r)
    assert 0 <= lo <= up
    return lo, up


def spanning_trees():
    trees = []
    for S in combinations(range(6), 3):
        parent = list(range(4))

        def find(a):
            while parent[a] != a:
                a = parent[a]
            return a
        ok = True
        for e in S:
            u, v = EDGES[e]
            ru, rv = find(u), find(v)
            if ru == rv:
                ok = False
                break
            parent[ru] = rv
        if ok:
            trees.append(S)
    assert len(trees) == 16, len(trees)
    return [tuple(e for e in range(6) if e not in S) for S in trees]   # chords


def admissible_triple(a, b, c):
    return (a + b + c) % 2 == 0 and a <= b + c and b <= a + c and c <= a + b


def build_labels():
    chords = spanning_trees()
    adm = {t for t in product(range(NMAX + 1), repeat=3) if admissible_triple(*t)}
    labels = []
    for lab in product(range(NMAX + 1), repeat=6):
        if not any(lab):
            continue
        if all(tuple(lab[i] for i in ve) in adm for ve in VERT_EDGES):
            dims = [n + 1 for n in lab]
            full = 1
            for d in dims:
                full *= d
            best = None
            for ch in chords:
                p = 1
                for e in ch:
                    p *= dims[e]
                p *= p
                best = p if best is None else min(best, p)
            U = min(full, best)
            assert U > 0
            labels.append((U, lab))
    return labels


def u_polys(N):
    U = [[1], [0, 2]]
    for n in range(2, N + 1):
        new = [0] * (n + 1)
        for i, c in enumerate(U[n - 1]):
            new[i + 1] += 2 * c
        for i, c in enumerate(U[n - 2]):
            new[i] -= c
        U.append(new)
    return U


UP = u_polys(NCHAR)


def bernstein_characters(beta):
    coeffs = []
    for i in range(NCHAR + 1):
        X2 = beta * beta * Fraction(i, NCHAR)
        z = sum(X2 ** k / (factorial(k) * factorial(k + 1)) for k in range(KTERMS + 1))
        assert z >= 1 and z + 1 > 0
        y = (z - 1) / (z + 1)
        assert 0 <= y < 1
        lg = 2 * sum(y ** (2 * k + 1) / (2 * k + 1) for k in range(24))
        coeffs.append(floor_to(lg, 12))
    # monomial expansion in t
    p = [Fraction(0)] * (NCHAR + 1)
    for i, b in enumerate(coeffs):
        base = b * comb(NCHAR, i)
        for j in range(NCHAR - i + 1):
            p[i + j] += base * comb(NCHAR - i, j) * (-1) ** j
    # substitute t=(1+x)/2
    q = [Fraction(0)] * (NCHAR + 1)
    for m, pm in enumerate(p):
        if pm:
            for l in range(m + 1):
                q[l] += pm * comb(m, l) / 2 ** m
    assert sum(q) == coeffs[-1]
    assert sum(c * (-1) ** l for l, c in enumerate(q)) == coeffs[0]
    # triangular back-substitution into U_n
    r = q[:]
    c = [Fraction(0)] * (NCHAR + 1)
    for n in range(NCHAR, -1, -1):
        c[n] = r[n] / UP[n][n]
        for idx, v in enumerate(UP[n]):
            r[idx] -= c[n] * v
    assert all(v == 0 for v in r)
    assert sum(cn * (n + 1) for n, cn in enumerate(c)) == coeffs[-1]       # U_n(1)=n+1
    assert sum(cn * (n + 1) * (-1) ** n for n, cn in enumerate(c)) == coeffs[0]
    return c


def prior_power(base, k):
    """Largest m/10^12 with (m/10^12)^256 <= base^k (exact integer bisection)."""
    P, Q = base.numerator, base.denominator
    assert P > 0 and Q > 0
    Pk, Qk = P ** k, Q ** k
    D = 10 ** 12
    rhs = Pk * D ** 256

    def ok(m):
        return m ** 256 * Qk <= rhs
    lo, hi = 0, D
    while ok(hi):
        lo, hi = hi, hi * 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if ok(mid):
            lo = mid
        else:
            hi = mid
    return Fraction(lo, D)


def run_beta(beta, labels):
    x = beta / 2
    zb = [z_bounds(x, n) for n in range(NCHAR + 1)]
    z0h_lo, z0h_up = zb[0]
    assert z0h_lo > 0
    A = [SCALE]
    for n in range(1, NCHAR + 1):
        v = zb[n][1] / z0h_lo * SCALE
        A.append(-((-v.numerator) // v.denominator))
    a = [Fraction(v, SCALE) for v in A]
    for n in range(1, NCHAR + 1):
        assert 0 <= a[n] <= x ** n / factorial(n + 1) + Fraction(1, SCALE)
    W = {1: A[:NMAX + 1], 2: [-((-v * v) // SCALE) for v in A[:NMAX + 1]]}
    assert W[2][0] == SCALE and all(w >= 0 for w in W[1] + W[2])

    W1, W2 = W[1], W[2]
    tot = 0
    for U, (e0, e1, e2, e3, e4, e5) in labels:
        tot += U * W1[e0] * W1[e1] * W1[e2] * W2[e3] * W2[e4] * W2[e5]
    E_fin = Fraction(tot, SCALE ** 6)

    Lp, Sp = {}, {}
    for p in (1, 2):
        first = 9 * (x ** 8 / factorial(9)) ** p
        ratio = Fraction(10, 9) * (x / 10) ** p
        assert 0 <= ratio < 1
        Lp[p] = ceil_to(first / (1 - ratio), 14)
        Sp[p] = sum((n + 1) * Fraction(W[p][n], SCALE) for n in range(NMAX + 1)) + Lp[p]
    tail = 3 * Lp[1] * Sp[1] ** 2 * Sp[2] ** 3 + 3 * Lp[2] * Sp[1] ** 3 * Sp[2] ** 2
    E = E_fin + tail
    assert E >= 0

    z0b_lo, z0b_up = z_bounds(beta, 0)
    H = min(1 + E, (z0b_up / z0h_lo ** 2) ** 3)

    c = bernstein_characters(beta)
    s = c[0] - sum(abs(c[n]) * (n + 1) * a[n] ** 2 for n in range(1, NCHAR + 1))
    ell = max(Fraction(0), 3 * s)
    expl = sum(ell ** k / factorial(k) for k in range(21))
    assert z0h_up > 0
    floor_bern = expl / z0h_up ** 6

    k = max(0, floor(Fraction(256 * 3) * (1 - a[1] ** 2) / 2))
    prior = prior_power(z0b_lo, k) / z0h_up ** 6

    L = max(1 - E, floor_bern, prior)
    assert H + L > 0, "non-positive denominator"
    assert L <= H, f"inconsistent bounds L={float(L)} H={float(H)}"
    delta = ceil_to((H - L) / (H + L), 14)
    Dint = delta * SCALE
    assert Dint.denominator == 1
    Dint = Dint.numerator
    passing = [d for d in STRIDES if 3 * Dint ** (2 * d) <= 10 ** (28 * d)]
    return L, H, tail, delta, passing


def main():
    labels = build_labels()
    count = len(labels)
    out = sys.stdout
    out.write("beta,count,floor_lower,hi_upper,tail_upper,tv_upper,passing_strides\n")
    for bs, beta in zip(BETA_STR, BETAS):
        L, H, tail, delta, passing = run_beta(beta, labels)
        out.write(",".join([
            bs, str(count),
            fmt(floor_to(L, 9)), fmt(ceil_to(H, 9)),
            fmt(ceil_to(tail, 9)), fmt(ceil_to(delta, 9)),
            ";".join(str(d) for d in passing),
        ]) + "\n")


if __name__ == "__main__":
    main()
