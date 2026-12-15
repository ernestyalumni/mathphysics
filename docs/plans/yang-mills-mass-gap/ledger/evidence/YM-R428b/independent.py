import sys, itertools
from fractions import Fraction as F
from math import gcd

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)

RS = [(1, 10), (1, 4), (1, 3), (1, 2)]
LS = [2, 4, 8, 16, 32, 64]
V = []


def chk(n, c):
    V.append((n, bool(c)))


def mm(X, Y):
    Yt = list(zip(*Y))
    return [[sum(a * b for a, b in zip(x, c)) for c in Yt] for x in X]


def mk(r):
    def loc(u, d, x, y):
        l = [t for t in (u, d, x, y) if t]
        n = len(l)
        if n == 0:
            return F(1)
        if n == 2:
            return r if l[0] == l[1] else F(0)
        if n == 4:
            c = ((l[0] == l[1]) * (l[2] == l[3]) + (l[0] == l[2]) * (l[1] == l[3])
                 + (l[0] == l[3]) * (l[1] == l[2]))
            return F(3, 5) * r * r * c
        return F(0)
    W = {(u, d): [[loc(u, d, x, y) for y in range(4)] for x in range(4)]
         for u in range(4) for d in range(4)}

    def E(a, b):
        P = W[a[0], b[0]]
        for j in range(1, len(a)):
            P = mm(P, W[a[j], b[j]])
        return sum(P[i][i] for i in range(4))
    return E


def chain(E, n):
    # Tr(T_n^L), L=2^k, k=1..6; T_n block-diagonal by parity of each component count
    grp = {}
    for s in itertools.product(range(4), repeat=n):
        grp.setdefault(tuple(s.count(k) % 2 for k in (1, 2, 3)), []).append(s)
    tr = {2 ** k: F(0) for k in range(1, 7)}
    for g in grp.values():
        N = len(g)
        M = [[None] * N for _ in range(N)]
        for i in range(N):
            for j in range(i, N):
                M[i][j] = M[j][i] = E(g[i], g[j])
        D = 1
        for row in M:
            for e in row:
                D = D * e.denominator // gcd(D, e.denominator)
        P = [[int(e * D) for e in row] for row in M]
        for k in range(1, 7):
            P = mm(P, P)
            tr[2 ** k] += F(sum(P[i][i] for i in range(N)), D ** (2 ** k))
    return tr


def cconv(x, y):
    n = len(x)
    z = [F(0)] * n
    for i, xi in enumerate(x):
        if xi:
            for j, yj in enumerate(y):
                z[(i + j) % n] += xi * yj
    return z


def sgn(x):
    return (x > 0) - (x < 0)


rows = {}
hdr = False
for ln in open(sys.argv[1]):
    ln = ln.strip()
    if ln == 'p,q,L,m,S,A,B,X,scale':
        hdr = True
    t = ln.split(',')
    if len(t) == 9 and t[0].isdigit():
        k = tuple(int(x) for x in t[:4])
        chk('dup %s' % (k,), k not in rows)
        rows[k] = [int(x) for x in t[4:]]
chk('header', hdr)
exp = {(p, q, L, m) for p, q in RS for L in LS for m in (1, 2)}
for k in sorted(rows):
    chk('unexpected row %s' % (k,), k in exp)

cells = {}
for p, q in sorted(RS):
    r = F(p, q)
    E = mk(r)
    ch = {n: chain(E, n) for n in (2, 4)}
    chk('flip Tr(T2^4)=Tr(T4^2) %d/%d' % (p, q), ch[2][4] == ch[4][2])
    for L in LS:
        tag = '%d/%d L=%d' % (p, q, L)
        a = 1 + 3 * r ** L
        c = [r * a] + [r ** (1 + d) + r ** (1 + L - d) for d in range(1, L)]
        rs = sum(c)
        u = max(a, rs)
        tr = {}
        pc = c
        for e in range(2, 9):
            pc = cconv(pc, c)
            if e in (2, 4, 8):
                tr[e] = L * pc[0]
        zero = (0,) * L
        if L in (2, 4):
            rl = [zero] + [tuple(k if i == j else 0 for i in range(L))
                           for j in range(L) for k in (1, 2, 3)]

            def Cf(x, y):
                if not any(x) and not any(y):
                    return a
                if not any(x) or not any(y):
                    return F(0)
                jx = next(i for i, t in enumerate(x) if t)
                jy = next(i for i, t in enumerate(y) if t)
                return c[(jy - jx) % L] if x[jx] == y[jy] else F(0)
            chk('T_%d elementwise C %s' % (L, tag),
                all(E(x, y) == Cf(x, y) for x in rl for y in rl))
        if a >= rs:
            b2 = tuple(1 if i < 2 else 0 for i in range(L))
            chk('bias vacuum->complement nonzero %s tie=%s' % (tag, a == rs), E(zero, b2) != 0)
        if rs >= a:
            if L < 3:
                chk('EXC uniform sector complete, no complement %s' % tag, False)
            else:
                b3 = tuple(1 if i < 3 else 0 for i in range(L))
                chk('bias uniform->complement nonzero %s' % tag,
                    sum(E(tuple(1 if i == j else 0 for i in range(L)), b3)
                        for j in range(L)) != 0)
        for m in (1, 2):
            S = ch[2 * m][L]
            A = a ** (2 * m) + 3 * tr[2 * m]
            B = a ** (4 * m) + 3 * tr[4 * m]
            X = u ** (2 * m)
            sc = q ** (2 * m * (L + 1)) * 5 ** (2 * m * L) * q ** (2 * m * L)
            key = (p, q, L, m)
            nm = '%s m=%d' % (tag, m)

            def I(v, e, f):
                w = F(v) * sc ** e
                chk('integral %s %s' % (f, nm), w.denominator == 1)
                return w.numerator
            Si, Ai, Bi, Xi = I(S, 1, 'S'), I(A, 1, 'A'), I(B, 2, 'B'), I(X, 1, 'X')
            chk('S>=A>=X>0 %s' % nm, Si >= Ai >= Xi > 0)
            chk('X^2<=B<=XA %s' % nm, Xi * Xi <= Bi <= Xi * Ai)
            chk('A^2<=(1+3L)B %s' % nm, Ai * Ai <= (1 + 3 * L) * Bi)
            fr = rows.get(key)
            if fr is None:
                chk('missing cell %s' % (key,), False)
            else:
                for f, x, y in zip('SABXs', fr, (Si, Ai, Bi, Xi, sc)):
                    chk('file %s %s' % (f, nm), x == y)
            eta = S - A
            cells[key] = dict(S=S, A=A, B=B, X=X, d=eta / S, lo=B / S ** 2,
                              up=(B + 2 * X * eta + eta * eta) / S ** 2)
        chk('B(m=1)=A(m=2) %s' % tag, cells[(p, q, L, 1)]['B'] == cells[(p, q, L, 2)]['A'])
        k1, k2 = (p, q, L, 1), (p, q, L, 2)
        if k1 in rows and k2 in rows:
            s1 = q ** (2 * (L + 1)) * 5 ** (2 * L) * q ** (2 * L)
            s2 = q ** (4 * (L + 1)) * 5 ** (4 * L) * q ** (4 * L)
            chk('file B(m=1)=A(m=2) %s' % tag, F(rows[k1][2], s1 ** 2) == F(rows[k2][1], s2))

for k in sorted(cells):
    z = cells[k]
    print(*k, z['d'], z['lo'], z['up'])

pw = []
for p, q in sorted(RS):
    for L in LS:
        c1, c2 = cells[(p, q, L, 1)], cells[(p, q, L, 2)]
        pur = c2['S'] / c1['S'] ** 2
        w = c1['up'] - c1['lo']
        pw.append(w)
        chk('purity contained %d/%d L=%d' % (p, q, L), c1['lo'] <= pur <= c1['up'])
        print('purity', p, q, L, pur, 'width', w)

dd, ww = [], []
for p, q in sorted(RS):
    for L in LS:
        c1, c2 = cells[(p, q, L, 1)], cells[(p, q, L, 2)]
        dd.append(sgn(c2['d'] - c1['d']))
        ww.append(sgn((c2['up'] - c2['lo']) - (c1['up'] - c1['lo'])))

P1 = cells[(1, 10, 4, 2)]['d'] < cells[(1, 10, 4, 1)]['d']
P2 = cells[(1, 2, 32, 2)]['d'] >= F(9, 10)
P3 = any(x > 0 for x in dd)
P4 = any(w < F(1, 100) for w in pw)
print('P1', P1)
print('P2', P2)
print('P3', P3)
print('P4', P4)
print('delta change signs +%d -%d 0:%d' % (dd.count(1), dd.count(-1), dd.count(0)))
print('width change signs +%d -%d 0:%d' % (ww.count(1), ww.count(-1), ww.count(0)))
bad = [n for n, ok in V if not ok]
print('VERDICTS total=%d pass=%d fail=%d' % (len(V), len(V) - len(bad), len(bad)))
for n in bad:
    print('FAIL', n)

# Return a failing exit status if the printed verdict reports a failed check.
sys.exit(bool(bad))
