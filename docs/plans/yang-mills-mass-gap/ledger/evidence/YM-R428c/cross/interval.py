import sys
from fractions import Fraction
from math import isqrt, floor

U = 10 ** 16
Z7 = range(7)


def die(msg):
    raise ValueError(msg)


class Ctx:
    def __init__(self, grams, floors):
        self.grams = grams
        self.floors = floors
        self.bcache = {}
        self.ecache = {}

    def gamma(self, k):
        try:
            return min(self.floors[Fraction(k, 8)], self.floors[Fraction(k + 1, 8)])
        except KeyError:
            die("missing floor table entry")

    def gram(self, k, tag):
        g = self.grams.get((k, tag))
        if g is None:
            die("missing gram")
        return g

    def basics(self, k, tag, q):
        key = (k, tag, q)
        r = self.bcache.get(key)
        if r is not None:
            return r
        G = self.gram(k, tag)
        s = 8 * q - k
        o = 1 - s
        yv = [0, o, s, 0, 0, 0, 0]
        Gy = [G[i][1] * o + G[i][2] * s for i in Z7]
        A = Gy[0]
        n = o * Gy[1] + s * Gy[2]
        h = o * Gy[3] + s * Gy[4]
        m = o * Gy[5] + s * Gy[6]
        r = (A, h, n, m, o, s)
        self.bcache[key] = r
        return r

    def R(self, k, tag, q, c, z):
        G = self.gram(k, tag)
        s = 8 * q - k
        o = 1 - s
        w = [Fraction(1), z * o, z * s, -o, -s, c * o, c * s]
        tot = 0
        for i in Z7:
            Gi = G[i]
            row = 0
            for j in Z7:
                row += Gi[j] * w[j]
            tot += w[i] * row
        return tot

    def mlow(self, k, tag, q, c, z):
        A, h, n, m, _, _ = self.basics(k, tag, q)
        return 2 * A - h + z * n + c * m

    def mhigh(self, k, tag, q, c, z, gam):
        d = gam - z
        if d <= 0:
            die("gamma-z not positive")
        return self.mlow(k, tag, q, c, z) + self.R(k, tag, q, c, z) / d

    def eend(self, k, q):
        key = (k, q)
        r = self.ecache.get(key)
        if r is not None:
            return r
        gam = self.gamma(k)
        A, h, n, m, _, _ = self.basics(k, "G", q)
        q2 = q * q
        a = 1 + q2 * n
        if a <= 0:
            die("nonpositive quadratic coefficient")
        b = 6 - q2 * (2 * A - h + q * m)
        D = b * b + 6 * q2 * a
        est = floor((-b * U + isqrt(D.numerator * U * U // D.denominator)) / (2 * a))

        def ge(kk):
            B = b + Fraction(2 * kk, U) * a
            return B < 0 or D >= B * B

        def gt(kk):
            B = b + Fraction(2 * kk, U) * a
            return B < 0 or D > B * B

        kf = est
        while not ge(kf):
            kf -= 1
        while ge(kf + 1):
            kf += 1
        kc = kf + 1 if gt(kf) else kf
        lower = Fraction(kf, U)
        t1 = Fraction(kc, U)
        if gam + t1 <= 0:
            die("gamma+t1 not positive")
        upper = t1 + q2 * self.R(k, "G", q, q, -t1) / (gam + t1)
        r = (lower, upper)
        self.ecache[key] = r
        return r


def up(X):
    if X < 0:
        die("sqrt of negative")
    N = -((-X.numerator * U * U) // X.denominator)  # ceil(X*U^2)
    k = isqrt(N)
    if k * k < N:
        k += 1
    return Fraction(k, U)


def evaluate(ctx, k, mode, l, r):
    if mode not in ("L", "R", "M"):
        die("bad mode")
    if not (Fraction(k, 8) <= l <= r <= Fraction(k + 1, 8)):
        die("bad interval")
    gam = ctx.gamma(k)
    el = ctx.eend(k, l)[0]
    eh = ctx.eend(k, r)[1]
    if not (0 < el <= eh < 6 < gam):
        die("range requirement failed")

    zs = {}
    for tag in ("A", "E", "T", "G"):
        zs[tag] = (6 - eh, 6 - el) if tag != "G" else (-eh, -el)

    def uu(tag):
        return ctx.mlow(k, tag, l, l, zs[tag][0])

    def vv(tag):
        return ctx.mhigh(k, tag, r, r, zs[tag][1], gam)

    def low(tag):
        delta = Fraction(1) if tag == "A" else Fraction(0)
        return el + delta * 3 * l * l / (2 * (6 - el)) - r * r * vv(tag)

    def high(tag):
        delta = Fraction(1) if tag == "A" else Fraction(0)
        return eh + delta * 3 * r * r / (2 * (6 - eh)) - l * l * uu(tag)

    if mode == "L":
        return min(low("A"), low("E"), low("T"))
    if mode == "R":
        return -high("A")

    q = (l + r) / 2
    iv = {}
    for tag in ("A", "G"):
        zl, zh = zs[tag]
        Rmax = max(ctx.R(k, tag, q, c, z) for c in (l, r) for z in (zl, zh))
        _, _, n, m, _, _ = ctx.basics(k, tag, q)
        err = up(Rmax) / (gam - zh)
        bnd = 2 * up(n) * err + err * err
        mzlo = max(Fraction(0), n - bnd)
        mzhi = n + bnd
        mclo = max(Fraction(0), m - 6 * bnd)
        mchi = m + 6 * bnd
        if err < 0 or mzlo > mzhi or mclo > mchi:
            die("invalid interval")
        iv[tag] = (mzlo, mzhi, mclo, mchi)
    vG = vv("G")
    uA = uu("A")
    den = 1 + 3 * l * l / (2 * eh * eh) + l * l * iv["G"][0]
    if den <= 0:
        die("nonpositive denominator")
    dep = (3 * r / el + 2 * r * vG + r * r * iv["G"][3]) / den
    deriv = (dep * (1 + 3 * r * r / (2 * (6 - eh) ** 2) + r * r * iv["A"][1])
             + 3 * r / (6 - eh) - 2 * l * uA - l * l * iv["A"][2])
    return min(low("E"), low("T"), -deriv)


def main():
    grams = {}
    with open(sys.argv[1]) as f:
        for line in f:
            p = line.split()
            if not p:
                continue
            k = int(p[0])
            tag = p[1]
            i = int(p[2])
            j = int(p[3])
            if not (0 <= i <= j < 7):
                die("bad index")
            G = grams.get((k, tag))
            if G is None:
                G = [[None] * 7 for _ in range(7)]
                grams[(k, tag)] = G
            v = Fraction(p[4])
            G[i][j] = v
            G[j][i] = v
    for G in grams.values():
        for row in G:
            for x in row:
                if x is None:
                    die("incomplete gram")

    floors = {}
    with open(sys.argv[2]) as f:
        for line in f:
            p = line.split()
            if len(p) < 7:
                continue
            a, b, E, g, h = (int(p[0]), int(p[1]), int(p[2]), int(p[3]), int(p[4]))
            if E != 9 or b == 0 or h == 0:
                continue
            q = Fraction(a, b)
            q8 = q * 8
            if q8.denominator == 1 and 5 <= q8 <= 16:
                floors[q] = Fraction(g, h)

    ctx = Ctx(grams, floors)
    out = []
    with open(sys.argv[3]) as f:
        for line in f:
            p = line.split()
            if not p:
                continue
            k = int(p[0])
            mode = p[1]
            l = Fraction(p[2])
            r = Fraction(p[3])
            if l > r:
                die("l>r")
            mg = evaluate(ctx, k, mode, l, r)
            val = floor(mg * U)
            out.append(" ".join(p[:5]) + " " + str(val))
    sys.stdout.write("\n".join(out) + ("\n" if out else ""))


if __name__ == "__main__":
    main()
