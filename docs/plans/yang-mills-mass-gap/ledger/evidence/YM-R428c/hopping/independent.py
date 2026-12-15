from fractions import Fraction as Fr
import math

D = 10**30
E18 = 10**18

# ---------- Bessel ratio bounds ----------
def sums(t, K):
    z = t * t / 4
    a, b = z.numerator, z.denominator
    res = {}
    for j in (1, 2, 3):
        N, Dn, ak = 1, 1, 1
        for k in range(1, K):
            ak *= a
            f = b * k * (k + j)
            N = N * f + ak
            Dn *= f
        ak *= a
        DK = Dn * b * K * (K + j)
        tK = Fr(ak, DK)
        r = z / ((K + 1) * (K + 1 + j))
        assert r < 1
        lo = Fr(N, Dn)
        res[j] = (lo, lo + tK / (1 - r))
    return res

_cache = {}
def bounds(t):
    if t in _cache:
        return _cache[t]
    K = 190 if t <= 64 else 500
    while True:
        S = sums(t, K)
        xl = t / 4 * S[2][0] / S[1][1]
        xh = t / 4 * S[2][1] / S[1][0]
        wl = t / 6 * S[3][0] / S[2][1]
        wh = t / 6 * S[3][1] / S[2][0]
        f = [math.floor(v * D) for v in (xl, xh, wl, wh)]
        if f[0] == f[1] and f[2] == f[3]:
            break
        K *= 2
        assert K <= 20000
    assert f[0] == f[1] and f[2] == f[3]
    _cache[t] = (f[0], f[2])
    return _cache[t]

# ---------- interval helpers ----------
def Fi(lo, hi):
    assert hi < 1
    return (lo / (1 - lo), hi / (1 - hi))

def uvwy(xl, xh, wl, wh):
    return (Fi(xl**4, xh**4), Fi(xl**2, xh**2),
            Fi(xl**3 * wl, xh**3 * wh), Fi(wl**4, wh**4))

def lin(c, I):
    lo = hi = Fr(c[0])
    for ci, (l, h) in zip(c[1:], I):
        if ci > 0:
            lo += ci * l
            hi += ci * h
        elif ci < 0:
            lo += ci * h
            hi += ci * l
    return lo, hi

COEF = {
    'a': (Fr(1, 8), Fr(7, 2), Fr(-3, 4), Fr(-9, 4), Fr(-1, 4)),
    'b': (Fr(0), Fr(1, 4), Fr(-1, 16), Fr(-3, 16), Fr(0)),
    'm': (Fr(1, 8), Fr(13, 2), Fr(-3, 2), Fr(-9, 2), Fr(-1, 4)),
    'h': (Fr(1, 8), Fr(5, 2), Fr(-1, 2), Fr(-3, 2), Fr(-1, 4)),
}

def box(X, W0):
    return Fr(X, D), Fr(X + 1, D), Fr(W0, D), Fr(W0 + 1, D)

def imul(p, q):
    cs = [p[0] * q[0], p[0] * q[1], p[1] * q[0], p[1] * q[1]]
    return (min(cs), max(cs))

# ---------- 1) ----------
def pmul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, u in enumerate(p):
        for k, v in enumerate(q):
            r[i + k] += u * v
    return r

Pc = [1, 0, -12, 0, 39, -37, 0, 12, 0, -3]
Q = [Pc[0]]
for i in range(1, 10):
    Q.append(Pc[i] + Q[i - 1])
assert Q[9] == 0
Q = Q[:9]
for j in range(8):
    al = 24 + 5 * j
    be = al + 5
    poly = [0] * 9
    for i, qi in enumerate(Q):
        term = [qi * 64**(8 - i)]
        for _ in range(i):
            term = pmul(term, [al, be])
        for _ in range(8 - i):
            term = pmul(term, [1, 1])
        for k, v in enumerate(term):
            poly[k] += v
    print('P', j, *poly)

# ---------- 2) ----------
e1 = 1 + Fr(5, 3) * Fr(63, 64) * (1 - Fr(25, 24 * 64**2))
e2 = (Fr(7, 8) - Fr(3, 8) - Fr(9, 4) / (2 + Fr(8, 3))
      - Fr(1, 4) / (4 * Fr(8, 3) - 4) + Fr(14, 12 * 42**2))
e3 = (Fr(5, 8) - Fr(1, 4) - Fr(3, 2) / (2 + Fr(263, 100))
      - Fr(1, 4) / (4 * Fr(263, 100) - 4)
      - (1 + Fr(3, 2) * (2 + Fr(8, 3)) + Fr(1, 4) * (4 * Fr(8, 3) - 4)) / (12 * 42**2))
print('S', e1.numerator, e1.denominator, e2.numerator, e2.denominator,
      e3.numerator, e3.denominator)

# ---------- 3) ----------
def fl18(v):
    return math.floor(v * E18)

def cert(iv):
    f0, f1 = fl18(iv[0]), fl18(iv[1])
    assert f0 == f1
    return f0

for n in [2500, 5450, 10000, 20000, 23898, 40000, 80000, 160000, 320000,
          640000, 1280000, 2560000]:
    t = Fr(n, 10000)
    X, W0 = bounds(t)
    xl, xh, wl, wh = box(X, W0)
    I = uvwy(xl, xh, wl, wh)
    iv = {k: lin(COEF[k], I) for k in 'abmh'}
    q = ((1 - xh**4) / 8, (1 - xl**4) / 8)
    c = imul(q, q)
    out = [cert(iv[k]) for k in 'abmh']
    out += [cert(imul(iv[k], c)) for k in 'abmh']
    print('G', n, X, W0, *out)

# ---------- 4) ----------
def evalnode(L, R):
    XL, WL = bounds(L)
    XR, WR = bounds(R)
    xl, wl = Fr(XL, D), Fr(WL, D)
    xh, wh = Fr(XR + 1, D), Fr(WR + 1, D)
    I = uvwy(xl, xh, wl, wh)
    hlo = lin(COEF['h'], I)[0]
    if hlo <= 0:
        return None, (XL, WL, XR, WR)
    alo, ahi = lin(COEF['a'], I)
    if alo > 0:
        return 'A', (XL, WL, XR, WR)
    if ahi < 0:
        return 'B', (XL, WL, XR, WR)
    xdl = max(Fr(0), 1 - xh**2 - 3 * xh / L)
    xdh = max(1 - xl**2 - 3 * xl / R, xdl)
    wdl = max(Fr(0), 1 - wh**2 - 5 * wh / L)
    wdh = max(1 - wl**2 - 5 * wl / R, wdl)
    up = (14 * xh**3 * xdh / (1 - xh**4)**2
          - 3 * xl * xdl / (2 * (1 - xl**2)**2)
          - 9 * (3 * xl**2 * xdl * wl + xl**3 * wdl) / (4 * (1 - xl**3 * wl)**2)
          - wl**3 * wdl / (1 - wl**4)**2)
    if up < 0:
        return 'D', (XL, WL, XR, WR)
    return None, (XL, WL, XR, WR)

def rec(L, R, d):
    tag, v = evalnode(L, R)
    if tag is None and d >= 24:
        tag = 'X'
    if tag is not None:
        print('I', L.numerator, L.denominator, R.numerator, R.denominator,
              tag, *v)
        return
    M = (L + R) / 2
    rec(L, M, d + 1)
    rec(M, R, d + 1)

for lft, rgt in [(1, 2), (2, 4), (4, 8), (8, 16), (16, 32), (32, 64)]:
    rec(Fr(lft), Fr(rgt), 0)

# ---------- 5) ----------
def sgn(target, n):
    t = Fr(n, E18)
    X, W0 = bounds(t)
    I = uvwy(*box(X, W0))
    lo, hi = lin(COEF[target], I)
    if lo > 0:
        s = 1
    elif hi < 0:
        s = -1
    else:
        assert False
    print('R', target, n, X, W0, s)
    return s

for target in ('m', 'a'):
    lo, hi = 1 * E18, 64 * E18
    assert sgn(target, lo) == 1
    assert sgn(target, hi) == -1
    while hi > lo + 1:
        mid = (lo + hi) // 2
        if sgn(target, mid) > 0:
            lo = mid
        else:
            hi = mid
