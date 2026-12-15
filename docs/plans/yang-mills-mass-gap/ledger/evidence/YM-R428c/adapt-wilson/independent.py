import sys
from fractions import Fraction
from math import comb, isqrt
from itertools import permutations, product

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

MS = {0, 100, 250, 300, 352, 395, 450, 500, 523, 545, 550, 575, 600, 625, 650, 675, 700, 750}


def h(b):
    return b * (48 + b * b) / (192 + 12 * b * b)


def solve_v(L, x):
    V = L ** 3

    def idx(s, ax, sg):
        return ((s[0] * L + s[1]) * L + s[2]) * 6 + ax * 2 + (0 if sg > 0 else 1)

    arcs = []
    for sx in range(L):
        for sy in range(L):
            for sz in range(L):
                for ax in range(3):
                    for sg in (1, -1):
                        arcs.append(((sx, sy, sz), ax, sg))
    N = len(arcs)
    assert N == 6 * V
    for i, a in enumerate(arcs):
        assert idx(*a) == i

    def head(a):
        s, ax, sg = a
        t = list(s)
        t[ax] = (t[ax] + sg) % L
        return tuple(t)

    preds = [[] for _ in range(N)]
    for i, a in enumerate(arcs):
        hd = head(a)
        for ax2 in range(3):
            for sg2 in (1, -1):
                if ax2 == a[1] and sg2 == -a[2]:
                    continue
                preds[idx(hd, ax2, sg2)].append(i)
    a0 = idx((0, 0, 0), 0, 1)
    rev = idx(head(arcs[a0]), 0, -1)

    parent = list(range(N))

    def find(u):
        while parent[u] != u:
            parent[u] = parent[parent[u]]
            u = parent[u]
        return u

    for perm in permutations(range(3)):
        if perm[0] != 0:
            continue
        for signs in product((1, -1), repeat=3):
            if signs[0] != 1:
                continue
            for i, (s, ax, sg) in enumerate(arcs):
                t = [0, 0, 0]
                for k in range(3):
                    t[perm[k]] = (signs[k] * s[k]) % L
                j = idx(tuple(t), perm[ax], sg * signs[ax])
                ri, rj = find(i), find(j)
                if ri != rj:
                    parent[ri] = rj
    roots = {}
    orb = [0] * N
    reps = []
    for i in range(N):
        r = find(i)
        if r not in roots:
            roots[r] = len(reps)
            reps.append(i)
        orb[i] = roots[r]
    n = len(reps)
    M = [[Fraction(0)] * (n + 1) for _ in range(n)]
    for j, c in enumerate(reps):
        M[j][j] += 1
        for a in preds[c]:
            M[j][orb[a]] -= x
        if c == a0:
            M[j][n] = Fraction(1)
    for col in range(n):
        p = next(r for r in range(col, n) if M[r][col] != 0)
        M[col], M[p] = M[p], M[col]
        inv = 1 / M[col][col]
        M[col] = [e * inv for e in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [e - f * g for e, g in zip(M[r], M[col])]
    y = [M[j][n] for j in range(n)]
    return y[orb[a0]] - 1 + y[orb[rev]]


def solve_Z(L, x):
    V = L ** 3
    E = 3 * V
    lam = [2, -2] if L == 2 else [2, 0, -2, 0]
    det = (1 - x * x) ** (E - V)
    for a, b, c in product(lam, repeat=3):
        det *= 1 - x * (a + b + c) + 5 * x * x
    return 1 / (det * det)


def ceil_frac(f):
    return -((-f.numerator) // f.denominator)


def parse_q(num, den):
    n, d = int(num), int(den)
    if n < 0 or d <= 0:
        raise ValueError("bad rational")
    return Fraction(n, d)


def main():
    recs = []
    with open(sys.argv[1]) as fh:
        for line in fh:
            t = line.split()
            if not t:
                continue
            if len(t) != 6:
                raise SystemExit("bad record")
            L, m = int(t[0]), int(t[1])
            if L not in (2, 4) or m not in MS:
                raise SystemExit("bad grid")
            try:
                M = parse_q(t[2], t[3])
                F0 = parse_q(t[4], t[5])
            except ValueError:
                raise SystemExit("bad rational")
            recs.append((L, m, M, F0))

    cache = {}
    out = []
    for L, m, M, F0 in recs:
        if (L, m) not in cache:
            x = h(Fraction(m, 1000))
            cache[(L, m)] = (x, h(Fraction(4 * m, 1000)), solve_v(L, x), solve_Z(L, x))
        x, r, v, Z = cache[(L, m)]
        E = 3 * L ** 3
        T = ceil_frac(M * 10 ** 36)
        nn = isqrt(T)
        if nn * nn < T:
            nn += 1
        w = Fraction(nn, 10 ** 18)
        out.append("base %d %d %d %d %d" % (L, m, (v.numerator * 10 ** 25) // v.denominator,
                                            (Z.numerator * 10 ** 25) // Z.denominator, nn))
        Ys = {}
        for K in range(1, 9):
            Y = E * Z * comb(K + 4, 3) * v ** (K + 1)
            Ys[K] = Y
            out.append("tail %d %d %d %d" % (L, m, K, ceil_frac(Y * 10 ** 25)))
        wlt1 = w < 1
        wp = [Fraction(1)]
        for _ in range(256):
            wp.append(wp[-1] * w)
        B0 = r * r * F0 / (1 - w) ** 2 if wlt1 else None
        terms = [B0 * wp[2 * j] for j in range(65)] if wlt1 else None
        for K in range(1, 9):
            Y = Ys[K]
            ok = wlt1 and v < 1 and Y < 1
            for p in (2, 4, 8, 16, 32, 64, 128, 256):
                for a in (4, 6, 8):
                    thr = Fraction(1, 10 ** a)
                    j = -1
                    if ok:
                        if p * (Y + terms[64]) <= thr:
                            lo, hi = 0, 64
                            while lo < hi:
                                mid = (lo + hi) // 2
                                if p * (Y + terms[mid]) <= thr:
                                    hi = mid
                                else:
                                    lo = mid + 1
                            j = lo
                    if j >= 0:
                        loss = min(Fraction(1), p * (Y + terms[j]) + wp[p])
                    else:
                        loss = Fraction(1)
                    f45 = int(wlt1 and 2 * wp[p] * 45 < 1)
                    f80 = int(wlt1 and 2 * wp[p] * 80 < 1)
                    out.append("case %d %d %d %d %d %d %d %d %d" % (
                        L, m, K, p, a, j, ceil_frac(loss * 10 ** 15), f45, f80))
    sys.stdout.write("\n".join(out) + "\n")


main()
