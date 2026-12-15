import sys
from fractions import Fraction
from math import comb, isqrt

def c(i):
    return i * (i + 2)

def cnt(i, j, k):
    if k < 0 or k > i + j:
        return 0
    return max(0, min(k, i) - max(0, k - j) + 1)

def mults(i, j):
    res = {}
    for n in range(0, (i + j) // 2 + 1):
        l = i + j - 2 * n
        m = cnt(i, j, n) - cnt(i, j, n - 1)
        res[l] = m
    return res

out = []

for i in range(97):
    for j in range(97):
        ms = mults(i, j)
        D = X = Y = Z = 0
        for l, m in ms.items():
            t = c(i) + c(j) - c(l)
            f = (l + 1) * m
            D += f
            X += f * t
            Y += f * abs(t)
            Z += f * t * t
        out.append("fusion %d %d %d %d %d %d" % (i, j, D, X, Y, Z))

for i in range(13):
    for j in range(13):
        ms = mults(i, j)
        for n in range(i + j + 1):
            w = i + j - 2 * n
            ts = []
            for l, m in ms.items():
                if m != 0 and l >= abs(w) and (l - w) % 2 == 0:
                    ts.append(c(i) + c(j) - c(l))
            vals = []
            for x in range(len(ts) + 1):
                p = 1
                for t in ts:
                    p *= (x - t)
                vals.append(p)
            out.append("block %d %d %d %s" % (i, j, n, " ".join(str(v) for v in vals)))

for i in range(11):
    for v0 in range(i + 1):
        for v2 in range(i + 1):
            sa = -1 if (v0 + v2) % 2 else 1
            v1 = i - v2
            v3 = i - v0
            for w0 in range(i + 1):
                for w2 in range(i + 1):
                    sb = -1 if (w0 + w2) % 2 else 1
                    w1 = i - w0
                    w3 = i - w2
                    out.append("pair %d %d %d %d %d %d %d %d %d %d" % (i, v0, v1, v2, v3, w0, w1, w2, w3, sa * sb))

N = 64
bn = [Fraction(1)]
for k in range(1, N + 1):
    bn.append(bn[-1] * (Fraction(1, 2) - (k - 1)) / k)

for r in (0, 1):
    a = Fraction(-8, 3)
    b = r * Fraction(5, 18)
    for n in range(1, N + 1):
        s = Fraction(0)
        for k in range((n + 1) // 2, n + 1):
            m = n - k
            if m > k:
                continue
            if m > 0 and b == 0:
                continue
            s += bn[k] * comb(k, m) * (b ** m) * (a ** (k - m))
        s = -Fraction(3, 2) * s
        out.append("coeff %d %d %d %d" % (r, n, s.numerator, s.denominator))

xs = [Fraction(0), Fraction(1, 256), Fraction(1, 32), Fraction(1, 16), Fraction(1, 10),
      Fraction(1, 8), Fraction(1, 4), Fraction(1, 3), Fraction(3, 8), Fraction(39, 100),
      Fraction(2, 5)]
for r in (0, 1):
    for x in xs:
        D = 1 - Fraction(8, 3) * x + r * Fraction(5, 18) * x * x
        if D <= 0:
            g = -1
        else:
            y = 36 * 10 ** 40 * D
            g = isqrt(y.numerator // y.denominator)
        out.append("gap %d %d %d %d" % (r, x.numerator, x.denominator, g))

sys.stdout.write("\n".join(out) + "\n")
