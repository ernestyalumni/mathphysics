import sys
from fractions import Fraction as Fr
from math import isqrt

def up(v, n):
    t = Fr(v) * 10**n
    return -((-t.numerator) // t.denominator)

def down(v, n):
    t = Fr(v) * 10**n
    return t.numerator // t.denominator

def upper(v, n):
    return Fr(up(v, n), 10**n)

def lower(v, n):
    return Fr(down(v, n), 10**n)

def root(r):
    n = up(r, 110)
    s = isqrt(n)
    if s * s < n:
        s += 1
    return Fr(s, 10**55)

Q = 10**45
MOM = {4: (Fr(6), Fr(1713, 16)), 2: (Fr(13, 2), Fr(251, 2)),
       0: (Fr(6), Fr(213, 2)), -2: (Fr(11, 2), Fr(181, 2))}

def pairs(d, x, c):
    if d == 4:
        return [(x * x, Fr(6))]
    return [(x * x, Fr(4)), (x, Fr(1, 2) + Fr(d, 4)), (c * x, Fr(3, 2))]

def HG(d, x, c):
    H = Fr(0)
    G = Fr(0)
    for p, w in pairs(d, x, c):
        H += w * p / (1 - p)
        G += w * p / (1 - p) ** 2
    return H, G

def R(x, c):
    return Fr(1, 4) + x / (1 + x) + 3 * c * x / (2 * (1 - c * x))

def A(h):
    h2 = h * h
    pw = h
    s = Fr(0)
    for j in range(36):
        s += pw / (2 * j + 1)
        pw *= h2
    return 2 * s

def A_low(h):
    return A(lower(h, 36))

def A_up(h):
    r = upper(h, 36)
    return A(r) + 2 * r**73 / (73 * (1 - r * r))

_log2 = {}
def log2_enc():
    if not _log2:
        h = Fr(1, 3)
        _log2['v'] = (A_low(h), A_up(h))
    return _log2['v']

_cache = {}
def neglog(v):
    if v in _cache:
        return _cache[v]
    t = Fr(v)
    k = 0
    while t < Fr(1, 2):
        t *= 2
        k += 1
    h = (1 - t) / (1 + t)
    lo = A_low(h)
    hi = A_up(h)
    if k:
        l2 = log2_enc()
        lo += k * l2[0]
        hi += k * l2[1]
    _cache[v] = (lo, hi)
    return _cache[v]

_cs = {}
def getCS(i):
    if i in _cs:
        return _cs[i]
    s = Fr(i, 100000)
    z = 24 * s
    Cs = Fr(0)
    Ss = Fr(0)
    term = Fr(1)
    for j in range(0, 124):
        if j > 0:
            term = term * z / j
        if j <= 121:
            if j % 2 == 0 and j <= 120:
                Cs += term
            elif j % 2 == 1:
                Ss += term
        if j == 122:
            Cs += term / (1 - z * z / (123 * 124))
        if j == 123:
            Ss += term / (1 - z * z / (124 * 125))
    res = (s, z, upper(Cs, 65), upper(Ss, 65))
    _cs[i] = res
    return res

def main():
    with open(sys.argv[1]) as fh:
        lines = [ln.split() for ln in fh.read().splitlines()]
    lines = [l for l in lines if l]
    if not lines:
        return
    ivals = [int(t) for t in lines[0]]
    cases = [(int(l[0]), int(l[1]), int(l[2])) for l in lines[1:] if len(l) >= 3]
    out = []
    for N, h1, h2 in cases:
        xl = Fr(h1, Q) ** 2
        xh = Fr(h1 + 1, Q) ** 2
        cl = Fr(h2, Q)
        ch = Fr(h2 + 1, Q)
        out.append("curve %d %d %d" % (N, down(R(xl, cl), 20), up(R(xh, ch), 20)))
        pre = {}
        for d in (4, 2, 0, -2):
            m2, m4 = MOM[d]
            Hl, _ = HG(d, xl, cl)
            Hh, Gh = HG(d, xh, ch)
            rho = xh * xh if d == 4 else xh
            F = rho / (1 - rho)
            B = root(F * m4)
            k = root(Hh)
            pre[d] = (m2, m4, Hl, Gh, F, B, k)
        for i in ivals:
            s, z, C, S = getCS(i)
            y = s * s
            if xh * (C + S) >= 1:
                out.append("skip %d %d" % (N, i))
                continue
            L = {}
            U = {}
            for d in (4, 2, 0, -2):
                m2, m4, Hl, Gh, F, B, k = pre[d]
                E = F * (C - 1)
                O = F * S
                if z > 0:
                    j = B * (S - z) / (24 * z)
                    b = B * (C - 1) / (24 * z)
                    p4 = m4 * (C - 1 - z * z / 2) / (576 * z * z)
                else:
                    j = b = p4 = Fr(0)
                a = k + j
                h2 = m2 / 2
                Ld = lower(max(h2, (h2 + Hl - 2 * k * j) / (1 + y * Gh)), 40)
                Ud = upper(h2 + p4 + ((1 - E) * (a * a + b * b) + 2 * O * a * b)
                           / ((1 - E) ** 2 - O * O), 40)
                L[d] = Ld
                U[d] = Ud
                out.append("mode %d %d %d %d %d" % (N, i, d, down(Ld, 40), up(Ud, 40)))
            f = max(L[2], L[0], L[-2])
            g = max(U[2], U[0], U[-2])
            lo = lower(xl * (1 + y * f) / (1 + y * U[4]), 30)
            hi = upper(min(xh * (C + S), xh * (1 + y * g) / (1 + y * L[4])), 30)
            if not (0 < lo <= hi <= 1):
                raise ArithmeticError("invalid ratio")
            gl = neglog(hi)[0]
            gu = neglog(lo)[1]
            p = 1 if (i > 0 and f > U[4]) else 0
            q = 1 if (i > 0 and L[2] > max(U[0], U[-2])) else 0
            r = 1 if (q and L[0] > U[-2]) else 0
            out.append("gap %d %d %d %d %d %d %d %d %d" % (
                N, i, down(lo, 20), up(hi, 20), down(gl, 20), up(gu, 20), p, q, r))
    sys.stdout.write("\n".join(out) + ("\n" if out else ""))

main()
