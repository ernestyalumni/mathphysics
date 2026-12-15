import sys
from fractions import Fraction
from math import comb, isqrt

Q = 10**45


def ceil_div(a, b):
    return -((-a) // b)


def M(x):
    x = Fraction(x)
    assert x >= 1
    L = x.numerator ** 256
    D = x.denominator ** 256

    def ok(m):
        return (D << m) >= L if m >= 0 else D >= (L << (-m))

    m = L.bit_length() - D.bit_length() + 2
    while ok(m - 1):
        m -= 1
    while not ok(m):
        m += 1
    return m


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


# Chebyshev-like U_i polynomials
U = [[1], [0, 1]]
for i in range(1, 60):
    nxt = [0] + U[i]
    for k, c in enumerate(U[i - 1]):
        nxt[k] -= c
    U.append(nxt)


def jdepth(N, Dn, pd):
    # least j>=0 with 2j*500*Dn >= 347*N*sqrt(pd)
    if N <= 0:
        return 0
    num = 347 * 347 * N * N * pd
    den = (1000 * Dn) ** 2
    j = isqrt(num // den)
    while j * j * den < num:
        j += 1
    return j


def jpow(N, Dn, pd):
    if N <= 0:
        return 0
    return ceil_div(347 * N * 2 * pd, 500 * Dn)


def finish(group, out):
    if group is None:
        return
    p, n, rows = group
    for d in (1000, 10**6, 10**9):
        Kv = Ktr = Ktv = -1
        vrow = None
        for (K, gated, R, W, TV, Bs) in rows:
            if gated:
                continue
            if Kv < 0 and 2 * d * R <= 1:
                Kv = K
                vrow = Bs
            if Ktr < 0 and d * W <= 1:
                Ktr = K
            if Ktv < 0 and d * TV <= 1:
                Ktv = K
        if Kv < 0:
            js = [-1] * 5
        elif n == 0:
            js = [0] * 5
        else:
            pd = p * d
            c = (16 * pd - 1).bit_length()
            js = []
            for X in vrow:
                T = Fraction(X, 256) + c
                js.append(jdepth(T.numerator, T.denominator, pd))
            T = Fraction(vrow[3], 256) + c
            js.append(jpow(T.numerator, T.denominator, pd))
        out.append("sel %d %d %d %d %d %d %s" % (p, n, d, Kv, Ktr, Ktv,
                                                 " ".join(map(str, js))))


def main():
    out = []
    group = None
    key = None
    hs = {}
    with open(sys.argv[1]) as f:
        for line in f:
            tk = line.split()
            if len(tk) != 7:
                raise ValueError('expected seven columns')
            p, n, K, h, u, v, z = map(int, tk[:7])
            if (p, n) != key:
                finish(group, out)
                for s in out:
                    print(s)
                out = []
                key = (p, n)
                group = (p, n, [])
                hs = {}
            hs[K] = h
            P = [0]
            for i in range(K + 1):
                hi = hs.get(i, 0)
                c = (i + 1) * hi
                if c:
                    ui = U[i]
                    if len(P) < len(ui):
                        P += [0] * (len(ui) - len(P))
                    for k, co in enumerate(ui):
                        P[k] += c * co
            C = Fraction(sum(co * 2 ** k for k, co in enumerate(P)), Q)
            P3 = pmul(pmul(P, P), P)
            s = 0
            for k in range(0, len(P3), 2):
                m = k // 2
                s += P3[k] * (comb(2 * m, m) // (m + 1))
            I = Fraction(s, Q ** 3)
            V = (2 * p) ** 3
            E = 3 * V
            mC = M(C)
            mI = M(I)
            B0 = E * mC
            B1 = (E - V + 1) * mC
            B2 = 3 * mC + (V - 1) * mI
            B = min(B0, B1, B2)
            a = Fraction(u, Q)
            b = Fraction(v, Q)
            c_ = Fraction(z, Q)
            r = Fraction(sum((i + 1) ** 2 for i in range(1, K + 1)), Q) if n != 0 else Fraction(0)
            g = c_ * (a + r)
            if g >= 1:
                gated = True
                R = W = TV = Fraction(-1)
                pr = (-1, -1, -1)
            else:
                gated = False
                y = min(Fraction(1), (b + (1 + g) ** 5 - 1) / (1 - g) ** 5)
                t = lambda j: a * y ** j + r
                A = p * E * t(4)
                D = p * E * t(3 if p == 2 else 4)
                R = 2 * A
                W = A + D
                TV = D + Fraction(7, 4) * A
                S = 10 ** 24
                pr = tuple(ceil_div((x * S).numerator, (x * S).denominator)
                           for x in (R, W, TV))
            group[2].append((K, gated, R, W, TV, (B0, B1, B2, B)))
            out.append("row " + " ".join(map(str,(p,n,K,mC,mI,B0,B1,B2,B,*pr))))
    finish(group, out)
    for s in out:
        print(s)


main()
