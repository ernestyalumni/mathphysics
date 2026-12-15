import sys
from fractions import Fraction as Fr
from math import ceil, floor, isqrt, factorial
from bisect import bisect_left

# ---- exact per-j Taylor data (independent of the input line) ----
N = 10000
SC = 10**18
F29 = factorial(29)
COEF = [10**(4 * (29 - m)) * (F29 // factorial(m)) for m in range(29)]
DEN0 = 10**116 * F29
GN = []; GD = []; HN = []; HD = []
for j in range(N):
    x = 2 * j
    pw = 1
    S = 0
    for m in range(29):
        S += pw * COEF[m]
        pw *= x            # after loop pw = (2j)^29
    q = 150000 - j         # 1/(1-2R/30) = 150000/(150000-j)
    En = S * q + pw * 150000
    Ed = DEN0 * q
    # G = E-1-2R-2R^2-4R^3/3 ; H = E-1-2R-2R^2
    GN.append(En * 3 * 10**12 - Ed * (3 * 10**12 + 6 * j * 10**8 + 6 * j * j * 10**4 + 4 * j**3))
    GD.append(3 * 10**12 * Ed)
    HN.append(En * 10**8 - Ed * (10**8 + 2 * j * 10**4 + 2 * j * j))
    HD.append(10**8 * Ed)

def build(v, z):
    """Return (Fs, bs, K, P, mono) for given exact v, z."""
    vn, vd, zn, zd = v.numerator, v.denominator, z.numerator, z.denominator
    Fs = []; bs = []
    for j in range(N):
        gd = GD[j]; hd = HD[j]
        num = (j * j * 30000 * zd * 16 * vd * gd + zn * j**3 * 16 * vd * gd
               + vn * GN[j] * 6 * 10**12 * zd)
        den = 6 * 10**12 * zd * 16 * vd * gd
        Fs.append(-((-num * SC) // den))          # round up at 1e-18
        num = (j * 2 * 10**4 * zd * 8 * vd * hd + zn * j * j * 8 * vd * hd
               + vn * HN[j] * 2 * 10**8 * zd)
        den = 2 * 10**8 * zd * 8 * vd * hd
        bs.append(-((-num * SC) // den))
    K = [j * 10**14 - Fs[j] for j in range(N)]    # (R-F)*1e18
    P = 0
    while P < N and bs[P] < SC:
        P += 1
    prefix = all(bs[j] >= SC for j in range(P, N))
    mono = prefix and all(K[j] <= K[j + 1] for j in range(P - 1))
    return Fs, bs, K, P, mono

def first_adm(tab, w, p):
    """First admissible j for given w, p; None if none."""
    Fs, bs, K, P, mono = tab
    g = w - p * w * w
    target = ceil(g * SC)
    j1 = max(0, ceil(w * 10**4))
    if mono:
        j = max(j1, bisect_left(K, target, 0, P))
        return j if j < P else None
    for j in range(max(j1, 0), N):   # fallback: plain scan
        if bs[j] < SC and K[j] >= target:
            return j
    return None

def main():
    lines = [l.split() for l in sys.stdin.read().splitlines() if l.strip()]
    out = []
    tab0 = build(Fr(2), Fr(2))
    out.append("b 5500 %d %d" % (tab0[0][5500], tab0[1][5500]))
    out.append("b 4000 %d %d" % (tab0[0][4000], tab0[1][4000]))
    cache = {}
    for parts in lines:
        n, r, h, lo, hi = map(int, parts[:5])
        if n > 0:
            t = Fr(n, 10000)
            D = t * (1 - Fr(r + 1, 10**24)**4)
            k = Fr(h, 10**24)
        else:
            t = None
            D = Fr(6)
            k = Fr(3, 2)
        # c rows
        es = []
        for e in (0, lo, hi, 2 * 10**16):
            if e not in es:
                es.append(e)
        for e in es:
            y = Fr(27, 64) - Fr(15 * e, 128 * 10**16)
            out.append("c %d %d %d" % (n, e, y.numerator) + " %d" % y.denominator)
        # u set
        us = {Fr(i, 1000) for i in range(451)}
        us |= {Fr(1, 256), Fr(1, 128), Fr(1, 64), Fr(1, 32), Fr(1, 16), Fr(1, 8)}
        if n > 0:
            ss = [Fr(1, 10000), Fr(1, 1000), Fr(1, 200), Fr(1, 100), Fr(1, 50),
                  Fr(1, 40), Fr(1, 32), Fr(1, 25), Fr(9, 200), Fr(1, 20), t,
                  Fr(1, 64 * ceil(6 * (1 + t))), 1 / (4 * (t + 6))]
            for s in ss:
                us.add(t * s)
        us = sorted(us)
        # variant tables
        if hi not in cache:
            v = Fr(hi, 10**16)
            m = isqrt(2 * hi * 10**16)
            if m * m < 2 * hi * 10**16:
                m += 1
            cache[hi] = build(v, Fr(m, 10**16))
        p2 = Fr(5, 64) + Fr(15 * lo, 128 * 10**16)
        variants = [(0, tab0, Fr(0)), (1, cache[hi], Fr(0)), (2, cache[hi], p2)]
        for a, tab, p in variants:
            bs = tab[1]
            for u in us:
                w = 8 * u / D
                j = first_adm(tab, w, p)
                if j is None:
                    j = -1; val = 0
                else:
                    val = floor(Fr(4 * k * 10**16 * (SC - bs[j]), SC))
                out.append("q %d %d %d %d %d %d" % (n, a, u.numerator, u.denominator, j, val))
    sys.stdout.write("\n".join(out) + "\n")

main()
