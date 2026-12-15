from fractions import Fraction as Fr
from collections import Counter
import itertools

E_OF = lambda L: 3 * L ** 3
GEO = {}


def geom(L):
    if L in GEO:
        return GEO[L]
    def vid(c): return (c[0] * L + c[1]) * L + c[2]
    def bond(c, i): return vid(c) * 3 + i
    def sh(c, i):
        d = list(c); d[i] = (d[i] + 1) % L; return tuple(d)
    verts = list(itertools.product(range(L), repeat=3))
    adj = {}
    for c in verts:
        for i in range(3):
            adj[bond(c, i)] = set()
    plaqs = []
    for c in verts:
        for i in range(3):
            for j in range(i + 1, 3):
                p = {bond(c, i), bond(sh(c, i), j), bond(sh(c, j), i), bond(c, j)}
                plaqs.append(frozenset(p))
    for p in plaqs:
        for a in p:
            adj[a] |= (p - {a})
    low = []
    if L == 4:
        for p in plaqs:
            low.append((0, p))
    for i in range(3):
        for c in verts:
            if c[i] == 0:
                s = set(); d = c
                for _ in range(L):
                    s.add(bond(d, i)); d = sh(d, i)
                low.append((1 << i, frozenset(s)))
    memo = {}
    def mis(S):
        if not S:
            return 0
        r = memo.get(S)
        if r is not None:
            return r
        v = min(S)
        r = max(mis(S - {v}), 1 + mis(S - adj[v] - {v}))
        memo[S] = r
        return r
    mC = [mis(s) for _, s in low]
    diag = Counter(mC)
    pairs = Counter()
    n = len(low)
    for a in range(n):
        for b in range(n):
            if a != b and low[a][0] == low[b][0]:
                q = mis(low[a][1] ^ low[b][1])
                pairs[(q, mC[a], mC[b])] += 1
    cnt = [0] * 8
    for s, _ in low:
        cnt[s] += 1
    GEO[L] = (n, cnt, diag, pairs)
    return GEO[L]


def hfun(b):
    return b * (48 + b * b) / (192 + 12 * b * b)


def twisted(L, t, x, full):
    E = E_OF(L); V = L ** 3
    n = bin(t).count("1")
    nu = 3 - n
    ev = [2, -2] if L == 2 else [2, 0, -2, 0]
    cs = Counter({0: 1})
    for _ in range(nu):
        nc = Counter()
        for a, c in cs.items():
            for e in ev:
                nc[a + e] += c
        cs = nc
    dv = Fr(1); dl = Fr(0)
    def add(val, der, ex):
        nonlocal dv, dl
        dv *= val ** ex
        if full:
            dl += ex * der / val
    add(1 - x * x, -2 * x, E - V)
    for a0, c in cs.items():
        P = 1 - a0 * x + 5 * x * x
        Pd = -a0 + 10 * x
        if L == 2 or n == 0:
            add(P, Pd, c * (2 ** n))
        else:
            for eps in itertools.product((1, -1), repeat=n - 1):
                s = 1 + sum(eps)
                f = P * P - 2 * s * s * x * x
                fd = 2 * P * Pd - 4 * s * s * x
                add(f, fd, c * (2 ** n))
    Z = 1 / (dv * dv)
    H = x * (-2 * dl) * Z if full else None
    return Z, H


def U(T, B0c, J0c, r, cap=None):
    B0 = min(T, B0c)
    J0 = min(B0, *J0c)
    if cap is not None:
        J0 = min(J0, cap)
    return (T - B0) * r ** 4 + (B0 - J0) * r ** 2 + J0


CACHE = {}


def compute(L, m):
    key = (L, m)
    if key in CACHE:
        return CACHE[key]
    beta = Fr(m, 1000)
    x = hfun(beta); r = hfun(4 * beta); u = r * 4 * beta / 6
    E = E_OF(L)
    Zs = []; H = None
    for t in range(8):
        Z, h = twisted(L, t, x, t == 0)
        Zs.append(Z)
        if t == 0:
            H = h
    Ff = []
    for f in range(8):
        s = sum((-1 if bin(f & t).count("1") % 2 else 1) * Zs[t] for t in range(8)) / 8
        if f == 0:
            s -= 1
        Ff.append(s)
    F = Zs[0] - 1
    # D0
    T = F * F
    U0 = U(T, (2 * H * F + 12 * F * F) / E, [H * F / E, H * F / E], r)
    D0 = 2 * U0
    # D1
    g = 2 if L == 2 else 4
    N, cnt, diag, pairs = geom(L)
    xg = x ** g
    lowf = [4 * xg * c for c in cnt]
    Fl = sum(lowf); Hl = g * Fl
    highf = [Ff[f] - lowf[f] for f in range(8)]
    Fh = F - Fl; Hh = H - Hl
    T1 = sum(lowf[f] * highf[f] for f in range(8))
    ULH = U(T1, (Hl * Fh + Fl * Hh + 12 * Fl * Fh) / E,
            [Hl * Fh / E, Hh * Fl / E], r, 4 * xg * Fh)
    T2 = sum(h * h for h in highf)
    UHH = U(T2, (2 * Hh * Fh + 12 * Fh * Fh) / E, [Hh * Fh / E], r)
    ll = Fr(0)
    for mc, c in diag.items():
        ll += c * (1 + 3 * u ** mc) ** 2
    for (q, a, b), c in pairs.items():
        ll += c * min(16 * r ** (2 * q), (1 + 3 * u ** a) * (1 + 3 * u ** b))
    LL = xg * xg * ll
    LH = 2 * ULH
    HH = UHH
    D1 = 2 * (LL + LH + HH)
    res = dict(F=F, H=H, Ff=Ff, D0=D0, D1=D1, LL=LL, LH=LH, HH=HH)
    CACHE[key] = res
    return res


def fl(q):
    return q.numerator * 10 ** 15 // q.denominator


MS = (0, 100, 200, 300, 370, 395, 396, 400, 450, 500, 550, 600, 650, 700, 750)
out = []
for L in (2, 4):
    for m in MS:
        d = compute(L, m)
        vals = [d["F"], d["H"]] + d["Ff"] + [d["D0"], d["D1"], d["LL"], d["LH"], d["HH"]]
        out.append("row %d %d %s" % (L, m, " ".join(str(fl(v)) for v in vals)))


def passes(L, method, den, m):
    d = compute(L, m)
    D = d["D0"] if method == 0 else d["D1"]
    return D * den < 1


for L in (2, 4):
    for method in (0, 1):
        for den in (80, 45):
            if passes(L, method, den, 750):
                best = 750
            else:
                lo, hi = 0, 750
                while hi - lo > 1:
                    mid = (lo + hi) // 2
                    if passes(L, method, den, mid):
                        lo = mid
                    else:
                        hi = mid
                best = lo
            out.append("edge %d %d %d %d" % (L, method, den, best))
for L in (2, 4):
    out.append("geom %d %s" % (L, " ".join(str(c) for c in geom(L)[1])))
print("\n".join(out))
