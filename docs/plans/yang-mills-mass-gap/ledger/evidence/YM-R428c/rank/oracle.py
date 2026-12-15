import sys
from fractions import Fraction as F
from math import comb, factorial, lcm
from operator import mul

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

LMAX = 8
NMAX = 12
D = lcm(*range(1, 80))
WT = [D // (j + 1) if j % 2 == 0 else 0 for j in range(80)]


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


_Q = {}


def Q(l, m):
    k = (l, m)
    if k in _Q:
        return _Q[k]
    p = [0] * (l + 1)
    for j in range(l // 2 + 1):
        p[l - 2 * j] = (-1) ** j * comb(l, j) * comb(2 * l - 2 * j, l)
    for _ in range(m):
        p = [i * c for i, c in enumerate(p)][1:] or [0]
    _Q[k] = p
    return p


_O = {}


def omz(e):
    if e not in _O:
        p = [0] * (2 * e + 1)
        for j in range(e + 1):
            p[2 * j] = (-1) ** j * comb(e, j)
        _O[e] = p
    return _O[e]


def integ(p):
    return sum((F(c, k + 1) for k, c in enumerate(p) if k % 2 == 0 and c), F(0))


_N = {}


def Nrm(l, m):
    m = abs(m)
    if (l, m) not in _N:
        q = Q(l, m)
        _N[(l, m)] = integ(pmul(pmul(q, q), omz(m)))
    return _N[(l, m)]


_J = {}


def Jn(key):
    if key in _J:
        return _J[key]
    la, ma, lb, mb, l, m = key
    e = (ma + mb + m) // 2
    T = pmul(pmul(pmul(Q(la, ma), Q(lb, mb)), Q(l, m)), omz(e))
    res = []
    for n in range(NMAX + 1):
        s = 0
        for k, t in enumerate(T):
            if t and (k + n) % 2 == 0:
                s += t * WT[k + n]
        res.append(s)
    _J[key] = res
    return res


def cvals(beta):
    c = []
    for l in range(LMAX + 1):
        S = Q(l, 0)
        tot = F(0)
        for n in range(NMAX + 1):
            pn = beta ** n / factorial(n)
            if pn == 0:
                continue
            s = F(0)
            for k, a in enumerate(S):
                if a and (n + k) % 2 == 0:
                    s += F(a, n + k + 1)
            tot += pn * s
        c.append(tot / 2 ** l)
    return c


def block_trace(entries, n):
    # entries: n x n Fractions
    L = 1
    for row in entries:
        for x in row:
            L = lcm(L, x.denominator)
    rows = [[int(x * L) for x in row] for row in entries]
    cols = list(zip(*rows))
    sq = [[sum(map(mul, r, c)) for c in cols] for r in rows]
    t4 = sum(sq[i][j] * sq[j][i] for i in range(n) for j in range(n))
    t1 = sum(rows[i][i] for i in range(n))
    return F(t4, L ** 4), F(t1, L)


def run(beta, m, K, c, pz, x1c, x2c):
    def X1(la, ma, lb, mb, l, mm):
        key = (la, abs(ma), lb, abs(mb), l, abs(mm))
        v = x1c.get(key)
        if v is None:
            J = Jn(key)
            v = sum(pz[n] * J[n] for n in range(NMAX + 1)) / D
            x1c[key] = v
        return v

    def X2(la, ma, lb, mb, l, mm):
        key = (la, abs(ma), lb, abs(mb), l, abs(mm))
        v = x2c.get(key)
        if v is None:
            v = F(Jn(key)[0], D)
            x2c[key] = v
        return v

    states = [(l, mm) for l in range(K + 1) for mm in range(-l, l + 1)]
    R = F(0)
    T1 = F(0)
    if m == 1:
        for M in range(-K, K + 1):
            blk = [s for s in states if s[1] == M]
            n = len(blk)
            ent = [[c[a[0]] * X1(a[0], a[1], b[0], b[1], 0, 0) / Nrm(*a)
                    for b in blk] for a in blk]
            r, t = block_trace(ent, n)
            R += r
            T1 += t
        S = sum((2 * l + 1) * c[l] for l in range(K + 1))
        assert T1 == S * c[0]
    else:
        for M in range(-2 * K, 2 * K + 1):
            blk = [(a1, a2) for a1 in states for a2 in states if a1[1] + a2[1] == M]
            n = len(blk)
            if n == 0:
                continue
            ent = []
            for (a1, a2) in blk:
                pre = c[a1[0]] * c[a2[0]] / (Nrm(*a1) * Nrm(*a2))
                row = []
                for (b1, b2) in blk:
                    mm = a1[1] - b1[1]
                    am = abs(mm)
                    s = F(0)
                    lo = max(am, abs(a2[0] - b2[0]))
                    hi = min(LMAX, a2[0] + b2[0])
                    for l in range(lo, hi + 1):
                        if (a2[0] + b2[0] + l) % 2:
                            continue
                        cl = c[l]
                        if cl == 0:
                            continue
                        x2 = X2(a2[0], a2[1], b2[0], b2[1], l, mm)
                        if x2 == 0:
                            continue
                        x1 = X1(a1[0], a1[1], b1[0], b1[1], l, mm)
                        if x1 == 0:
                            continue
                        s += cl / Nrm(l, am) * x1 * x2
                    row.append(pre * s)
                ent.append(row)
            r, t = block_trace(ent, n)
            R += r
            T1 += t
        S = sum((2 * l + 1) * c[l] for l in range(K + 1))
        assert T1 == S ** 2 * c[0] ** 2
    return R


def main():
    betas = [F(0), F(3, 5), F(6, 5), F(7, 5), F(3, 2), F(8, 5), F(2)]
    out = []
    for beta in betas:
        c = cvals(beta)
        pz = [beta ** n / factorial(n) for n in range(NMAX + 1)]
        x1c = {}
        x2c = {}
        for m in (1, 2):
            for K in (3, 4):
                R = run(beta, m, K, c, pz, x1c, x2c)
                out.append("%d %d %d %d %d %d" % (beta.numerator, beta.denominator,
                                                  m, K, R.numerator, R.denominator))
    print("\n".join(out))


main()
