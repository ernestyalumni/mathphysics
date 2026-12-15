# Independent reconstruction. Coordinator replaced three fixed dimensions by actual sector sizes.
import sys, csv
from fractions import Fraction as F
from itertools import product
from operator import mul
from math import gcd

Q = [10, 4, 3, 2]; DEP = [0, 1, 2, 4, 8, 16]; PS = [2, 4, 8, 16, 32, 64]; MU = [1, 3, 3, 6]
SC = 10 ** 14; REPS = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)]; BM = [1, 3, 3, 1]
PROF = [(1, 1, 1, 1), (1, -1, 1, -1), (1, 0, -1, 0), (0, 1, 0, -1)]
SP = [2, 4, 8, 16, 32, 64, 128]
NAMES = ['U', 'vac', 'k0', 'kpi', 'khalf'] + ['S%d' % p for p in SP]
fails = []
def fail(m):
    fails.append(m); print('FAIL', m, file=sys.stderr)

def build(q):
    c = 5 * q * q
    def M(l, r, u, d):
        g = [x for x in (l, r, u, d) if x]
        if not g: return c
        if len(g) == 2: return 5 * q if g[0] == g[1] else 0
        if len(g) == 4:
            a, b, e, f = g
            return 3 * ((a == b and e == f) + (a == e and b == f) + (a == f and b == e))
        return 0
    W = [[[[M(l, r, u, d) for r in range(4)] for l in range(4)] for d in range(4)] for u in range(4)]
    def mm(A, B): return [[sum(A[i][k] * B[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    allst = list(product(range(4), repeat=4)); blocks = []
    for rep in REPS:
        st = [s for s in allst if tuple(s.count(k) % 2 for k in (1, 2, 3)) == rep]
        T = []
        for a in st:
            row = []
            for b in st:
                P = W[a[0]][b[0]]
                for i in (1, 2, 3): P = mm(P, W[a[i]][b[i]])
                row.append(sum(P[i][i] for i in range(4)))
            T.append(row)
        blocks.append((st, T))
    return c, blocks

def sq(P):
    n = len(P); cols = list(zip(*P)); R = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n): R[i][j] = R[j][i] = sum(map(mul, P[i], cols[j]))
    return R
def mv(T, v): return [sum(map(mul, r, v)) for r in T]
def dot(a, b): return sum(map(mul, a, b))

def compute(q):
    c, blocks = build(q); cs = c ** 4; g = 0
    for st, T in blocks:
        if any(T[i][j] != T[j][i] for i in range(len(T)) for j in range(len(T))): fail('asym q%d' % q)
        for r in T:
            for x in r: g = gcd(g, x)
    blocks = [(st, [[x // g for x in r] for r in T]) for st, T in blocks]
    raw = {p: 0 for p in SP}
    for (st, T), m in zip(blocks, BM):
        P = T
        for k in range(1, 7):
            P = sq(P); raw[2 ** k] += m * sum(P[i][i] for i in range(len(P)))
        raw[128] += m * sum(x * x for r in P for x in r)
    S = {p: F(raw[p] * g ** p, c ** (4 * p)) for p in SP}
    Us = []
    for st, T in blocks:
        w = [1] * len(st)
        for _ in range(32): w = mv(T, w)
        w2 = mv(T, w)
        for a, b in zip(w, w2):
            if a <= 0: fail('U denominator q%d' % q)
            else: Us.append(F(b * g, a * cs))
    U = max(Us)
    def quots(T, v):
        ws = [v]
        for _ in range(17): ws.append(mv(T, ws[-1]))
        out = {}
        for j in DEP:
            d = dot(ws[j], ws[j])
            if d <= 0: fail('seed norm q%d j%d' % (q, j)); d = 1
            out[j] = F(dot(ws[j], ws[j + 1]) * g, d * cs)
        return out
    idx0 = {s: i for i, s in enumerate(blocks[0][0])}; idx1 = {s: i for i, s in enumerate(blocks[1][0])}
    v = [0] * len(idx0); v[idx0[(0, 0, 0, 0)]] = 1
    qs = [quots(blocks[0][1], v)]
    for f in PROF:
        v = [0] * len(idx1)
        for x, fx in enumerate(f): v[idx1[tuple(1 if i == x else 0 for i in range(4))]] = fx
        qs.append(quots(blocks[1][1], v))
    if qs[3] != qs[4]: fail('khalf profiles differ q%d' % q)
    return U, S, {j: [U, qs[0][j], qs[1][j], qs[2][j], qs[3][j]] for j in DEP}

def main():
    if hasattr(sys, 'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
    recs = {}
    for row in csv.reader(open(sys.argv[1], newline='')):
        row = [x.strip() for x in row]
        if not row or not row[0].isdigit(): continue
        try:
            if len(row) != 14: raise ValueError
            key = (int(row[0]), int(row[1]))
            if key in recs: fail('duplicate %s' % (key,))
            recs[key] = [F(x) for x in row[2:]]
        except (ValueError, ZeroDivisionError): fail('bad row %s' % row[:2])
    for q in Q:
        for j in DEP:
            if (q, j) not in recs: fail('missing record %d,%d' % (q, j))
    if len(recs) != 24 or set(recs) != {(q, j) for q in Q for j in DEP}: fail('grid mismatch')
    C = {}; Sf = {}
    for q in Q:
        U, S, tab = compute(q); Sf[q] = S
        for j in DEP:
            C[(q, j)] = tab[j]
            if (q, j) in recs:
                mine = tab[j] + [S[p] for p in SP]
                for n, a, b in zip(NAMES, mine, recs[(q, j)]):
                    if a != b: fail('mismatch q%d j%d %s' % (q, j, n))
    cache = {}
    def bvec(q, j, mode):
        v = C[(q, j)][1:]
        return v if mode == 'all' else [v[0]] + C[(q, 0)][2:]
    def mom(q, j, mode, e):
        key = (q, j, mode, e)
        if key not in cache:
            bs = bvec(q, j, mode); ns = [b.numerator ** e for b in bs]; ds = [b.denominator ** e for b in bs]
            den = 1
            for d in ds: den *= d
            num = 0
            for i in range(4):
                t = MU[i] * ns[i]
                for k in range(4):
                    if k != i: t *= ds[k]
                num += t
            cache[key] = (num, den)
        return cache[key]
    dl = {}; Av = {}; dfc = {}
    for q in Q:
        for p in PS:
            Sp, S2 = Sf[q][p], Sf[q][2 * p]; S0, S1 = Sp.numerator, Sp.denominator
            for j in DEP:
                U, vac = C[(q, j)][0], C[(q, j)][1]
                if not 0 < vac <= U: fail('vac outside (0,U] q%d j%d' % (q, j))
                vn, vd = vac.numerator ** p * U.denominator ** p, vac.denominator ** p * U.numerator ** p
                dfc[(q, j, p)] = (vd - vn, vd)
                for mode in ('all', 'vac'):
                    A = mom(q, j, mode, p); B = mom(q, j, mode, 2 * p)
                    x = max(abs(b) for b in bvec(q, j, mode)); X0, X1 = x.numerator ** p, x.denominator ** p
                    e0 = S0 * A[1] - A[0] * S1; e1 = S1 * A[1]
                    if e0 < 0: fail('negative eta %s' % ((q, p, j, mode),))
                    d = (e0, A[1] * S0); dl[(q, j, p, mode)] = d; Av[(q, j, p, mode)] = A
                    P = (S2.numerator * S1 * S1, S2.denominator * S0 * S0)
                    lo = (B[0] * S1 * S1, B[1] * S0 * S0)
                    u0 = B[0] * X1 * e1 * e1 + 2 * X0 * e0 * B[1] * e1 + e0 * e0 * B[1] * X1
                    up = (u0 * S1 * S1, B[1] * X1 * e1 * e1 * S0 * S0)
                    if not (lo[0] * P[1] <= P[0] * lo[1] and P[0] * up[1] <= up[0] * P[1]):
                        fail('purity bounds %s' % ((q, p, j, mode),))
                    fl = lambda t: t[0] * SC // t[1]
                    print(q, p, j, mode, fl(d), fl(lo), fl(up), (vd - vn) * SC // vd)
    ch = {}
    for q in Q:
        for p in PS:
            ch[(q, p)] = next((j for j in DEP if 0 < C[(q, j)][1] <= C[(q, j)][0]
                               and dfc[(q, j, p)][0] * 10 ** 6 <= dfc[(q, j, p)][1]), None)
            print('chosen q=%d p=%d depth=%s' % (q, p, ch[(q, p)]), file=sys.stderr)
    le = lambda a, b: a[0] * b[1] <= b[0] * a[1]
    a1 = all(le(dl[(q, DEP[i + 1], p, 'all')], dl[(q, DEP[i], p, 'all')])
             for q in (10, 4, 3) for p in PS for i in range(5))
    d4, d0 = dl[(4, 4, 64, 'all')], dl[(4, 0, 64, 'all')]
    a2 = 10 * d4[0] * d0[1] < d0[0] * d4[1]
    a3 = all(ch[(q, p)] is not None for q in (10, 4, 3) for p in PS)
    x, y = Av[(4, 4, 2, 'all')], Av[(4, 16, 2, 'vac')]
    a4 = x[0] * y[1] > y[0] * x[1]
    for n, ok in (('A1', a1), ('A2', a2), ('A3', a3), ('A4', a4)):
        print('prediction', n, 'holds' if ok else 'FAILED', file=sys.stderr)
    print('q=2 stress test is reported in the rows and chosen depths above', file=sys.stderr)
    print('result:', 'FAIL (%d)' % len(fails) if fails else 'OK', file=sys.stderr)
    sys.exit(1 if fails else 0)
main()
