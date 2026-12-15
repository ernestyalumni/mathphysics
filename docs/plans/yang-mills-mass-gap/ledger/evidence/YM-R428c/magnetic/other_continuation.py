import sys
from fractions import Fraction

S = 10 ** 20
P65 = 10 ** 65
IS = [0, 1, 3, 10, 30, 100, 200, 300, 500, 750, 1000, 1250, 1500, 2000, 2500, 3000, 4000]


def dn(v):
    return (v.numerator * S) // v.denominator


def upc(v):
    return -((-v.numerator * S) // v.denominator)


def build_h():
    ms = []
    for v in range(8):
        for a in range(3):
            for b in range(a + 1, 3):
                m = 0
                for bit in (3 * v + a, 3 * (v ^ (1 << a)) + b,
                            3 * (v ^ (1 << b)) + a, 3 * v + b):
                    m ^= 1 << bit
                ms.append(m)
    basis = {}
    kernel = []
    for idx, m in enumerate(ms):
        vec = m
        comp = 1 << idx
        while vec:
            p = vec.bit_length() - 1
            if p in basis:
                bv, bc = basis[p]
                vec ^= bv
                comp ^= bc
            else:
                basis[p] = (vec, comp)
                break
        if vec == 0:
            kernel.append(comp)
    combos = [0]
    for k in kernel:
        combos += [c ^ k for c in combos]
    h = [0] * 25
    for c in combos:
        h[bin(c).count("1")] += 1
    return h


H_COUNTS = build_h()


def up65(fr):
    n = fr.numerator * P65
    return Fraction(-((-n) // fr.denominator), P65)


_cc = {}
_hc = {}


def ch(x, odd):
    cache = _hc if odd else _cc
    if x in cache:
        return cache[x]
    j = 1 if odd else 0
    last = 121 if odd else 120
    term = x if odd else Fraction(1)
    total = Fraction(0)
    x2 = x * x
    while True:
        total += term
        if j == last:
            break
        term = term * x2 / ((j + 1) * (j + 2))
        j += 2
    k = last + 2
    omitted = term * x2 / (k * (k - 1))
    den = 1 - x2 / ((k + 2) * (k + 1))
    r = up65(total + omitted / den)
    cache[x] = r
    return r


_rc = {}


def RR(x):
    if x in _rc:
        return _rc[x]
    C = ch(x, False)
    H = ch(x, True)
    hp = [Fraction(1)]
    cp = [Fraction(1)]
    for _ in range(24):
        hp.append(hp[-1] * H)
        cp.append(cp[-1] * C)
    R = sum(H_COUNTS[j] * hp[j] * cp[24 - j] for j in range(25)) - 1 - 12 * x * x
    y = 24 * x
    RO = ch(y, False) - 1 - y * y / 2
    _rc[x] = (R, RO)
    return _rc[x]


def dec_bounds(d):
    L = Fraction(0)
    t = Fraction(1)
    for j in range(10):
        if j:
            t = t * Fraction(-1, d) / j
        L += t
    # t is (-1/d)^9/9!; compute (1/d)^10/10!
    e = Fraction(1, d) ** 10
    f = 1
    for j in range(2, 11):
        f *= j
    return L, L + e / f


DB = {45: dec_bounds(45), 80: dec_bounds(80)}


def dec(l, u, d):
    Ld, Ud = DB[d]
    if l > Ud:
        return 1
    if u < Ld:
        return -1
    return 0


def LU(rec, s, R, f8=False):
    N, q, f, L0, U0, CL, CU = rec
    s2 = s * s
    sub = R * U0 if (f != 8 or f8) else 0
    L = max(Fraction(0), L0 + s2 * CL - sub)
    U = U0 + s2 * CU + R * U0
    return L, U


def F(y, A, B):
    return (1 + y * A) / (1 + y * B) ** 2


def extremes(s2, A, B):
    ys = [Fraction(0)]
    if s2 > 0:
        ys.append(s2)
        if A * B != 0:
            ys0 = (A - 2 * B) / (A * B)
            if 0 < ys0 < s2:
                ys.append(ys0)
    vals = [F(y, A, B) for y in ys]
    return min(vals), max(vals)


def main():
    recs = []
    with open(sys.argv[1]) as fh:
        for line in fh:
            p = line.split()
            if not p:
                continue
            recs.append((int(p[1]), int(p[2]), int(p[3]), Fraction(p[4]),
                         Fraction(p[5]), Fraction(p[6]), Fraction(p[7])))
    out = []
    out.append("faces " + " ".join(str(v) for v in H_COUNTS))

    data = {}
    for r in recs:
        key = (r[0], r[1])
        if key not in data or r[2] == 8 or data[key][2] != 8:
            data[key] = r
    keys = sorted(data)

    for key in keys:
        N, q = key
        for i in IS:
            s = Fraction(i, 100000)
            R, RO = RR(q * s)
            out.append("tail %d %d %d %d %d" % (N, q, i, upc(R), upc(RO)))

    for r in recs:
        N, q, f = r[0], r[1], r[2]
        for i in IS:
            s = Fraction(i, 100000)
            R, _ = RR(q * s)
            L, U = LU(r, s, R, f8=False)
            out.append("trace %d %d %d %d %d %d" % (N, q, i, f, dn(L), upc(U)))

    for key in keys:
        N, q = key
        k2 = (N, 2 * q)
        if k2 not in data:
            continue
        rq = data[key]
        r2 = data[k2]
        assert rq[2]==r2[2]==8 and rq[3]>0 and r2[3]>0
        L0q, U0q, CLq, CUq = rq[3:7]
        L02, U02, CL2, CU2 = r2[3:7]
        aq = CLq / U0q if U0q != 0 else Fraction(0)
        a2 = CL2 / U02 if U02 != 0 else Fraction(0)
        bq = CUq / L0q if L0q != 0 else None
        b2 = CU2 / L02 if L02 != 0 else None
        for i in IS:
            s = Fraction(i, 100000)
            s2 = s * s
            Rq, ROq = RR(q * s)
            R2, RO2 = RR(2 * q * s)
            Lq, Uq = LU(rq, s, Rq)
            L2, U2 = LU(r2, s, R2)
            l = L2 / (Uq * Uq) if Uq != 0 else Fraction(0)
            u = min(Fraction(1), U2 / (Lq * Lq)) if Lq != 0 else Fraction(1)
            t1 = b2 is not None and (1 + s2 * aq) ** 2 > 1 + s2 * b2 + R2
            t2 = bq is not None and (1 + s2 * bq + Rq) ** 2 < 1 + s2 * a2
            change = 1 if t1 else (-1 if t2 else 0)
            out.append("point %d %d %d %d %d %d %d %d" % (
                N, q, i, dn(l), upc(u), dec(l, u, 45), dec(l, u, 80), change))
            for label, remq, rem2 in (("bound", Rq, R2), ("old", ROq, RO2)):
                if i > 0:
                    Bq = bq + remq / s2 if bq is not None else None
                    B2 = b2 + rem2 / s2 if b2 is not None else None
                else:
                    Bq, B2 = bq, b2
                if U0q == 0 or Bq is None:
                    lo = Fraction(0)
                else:
                    mn, _ = extremes(s2, a2, Bq)
                    lo = L02 / (U0q * U0q) * mn
                if L0q == 0 or B2 is None:
                    hi = Fraction(1)
                else:
                    _, mx = extremes(s2, B2, aq)
                    hi = min(Fraction(1), U02 / (L0q * L0q) * mx)
                out.append("%s %d %d %d %d %d %d %d" % (
                    label, N, q, i, dn(lo), upc(hi), dec(lo, hi, 45), dec(lo, hi, 80)))
    sys.stdout.write("\n".join(out) + "\n")


main()
