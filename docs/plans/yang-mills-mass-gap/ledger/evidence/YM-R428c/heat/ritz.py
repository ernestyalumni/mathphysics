import sys
from fractions import Fraction
from math import isqrt, floor, ceil, gcd

T18 = 10 ** 18
FAMS = "BVUC"


def lcm(a, b):
    return a * b // gcd(a, b)


def load(path):
    with open(path) as f:
        toks = f.read().split()
    tables = {}
    for k in range(0, len(toks) - 6, 7):
        fam, J, i, j, g, kk, s = toks[k:k + 7]
        J = int(J)
        i = int(i)
        j = int(j)
        t = tables.setdefault((fam, J), ({}, {}, {}))
        vals = (Fraction(g), Fraction(kk), Fraction(s))
        for tab, v in zip(t, vals):
            tab[(i, j)] = v
            tab[(j, i)] = v
    return tables


def entry(tab, i, j):
    return tab.get((i, j), Fraction(0))


def compress(tab, c, d, s, t):
    pw = [c ** n for n in range(d + 1)]
    tot = Fraction(0)
    for n in range(d + 1):
        for m in range(d + 1):
            v = tab.get((4 * n + s, 4 * m + t))
            if v is not None:
                tot += pw[n] * pw[m] * v
    return tot


def bounds_ratio(h, g):
    x = h / g * T18
    return floor(x), ceil(x)


def bounds_pair(g00, g01, g11, h00, h01, h11):
    a = g00 * g11 - g01 * g01
    b = -(h00 * g11 + h11 * g00 - 2 * h01 * g01)
    cc = h00 * h11 - h01 * h01
    L = 1
    for x in (a, b, cc):
        L = lcm(L, x.denominator)
    A = int(a * L)
    B = int(b * L)
    C = int(cc * L)
    disc = B * B - 4 * A * C
    if disc < 0:
        raise ValueError("negative discriminant")
    N = disc * T18 * T18
    r = isqrt(N)
    perfect = (r * r == N)
    rc = r if perfect else r + 1
    q = 2 * A
    m = -B * T18
    lo_floor = (m - rc) // q
    lo_ceil = -((-(m - r)) // q)
    hi_floor = (m + r) // q
    hi_ceil = -((-(m + rc)) // q)
    return (lo_floor, lo_ceil), (hi_floor, hi_ceil)


def main():
    tables = load(sys.argv[1])
    cs = []
    with open(sys.argv[2]) as f:
        for line in f:
            p = line.split()
            if p:
                cs.append(Fraction(p[0]))
    out = []
    for c in cs:
        for fam in FAMS:
            for J in range(1, 7):
                Gt, Kt, St = tables.get((fam, J), ({}, {}, {}))
                half = c / 2
                Ht = {}
                for key in set(Kt) | set(St):
                    Ht[key] = entry(Kt, *key) - half * entry(St, *key)
                for d in range(6):
                    def GG(s, t):
                        return compress(Gt, c, d, s, t)

                    def HH(s, t):
                        return compress(Ht, c, d, s, t)

                    g00, g01, g11 = GG(0, 0), GG(0, 1), GG(1, 1)
                    g22, g33 = GG(2, 2), GG(3, 3)
                    if not (g00 > 0 and g00 * g11 - g01 * g01 > 0
                            and g22 > 0 and g33 > 0):
                        raise ValueError("G' not positive definite")
                    h00, h01, h11 = HH(0, 0), HH(0, 1), HH(1, 1)
                    lo, hi = bounds_pair(g00, g01, g11, h00, h01, h11)
                    e = bounds_ratio(HH(2, 2), g22)
                    t = bounds_ratio(HH(3, 3), g33)
                    vals = [lo[0], lo[1], hi[0], hi[1],
                            e[0], e[1], t[0], t[1]]
                    out.append(" ".join([str(c), fam, str(J), str(d)]
                                        + [str(v) for v in vals]))
    sys.stdout.write("\n".join(out) + ("\n" if out else ""))


if __name__ == "__main__":
    main()
