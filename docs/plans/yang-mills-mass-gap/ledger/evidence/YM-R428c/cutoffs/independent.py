from fractions import Fraction
from decimal import Decimal, getcontext, ROUND_CEILING
import sys

getcontext().prec = 160
Q = 10**24
S25 = 10**25
# k_i and N supplied from design.md before the first run. See reader.md.

def dceil(x):
    return int(x.to_integral_value(rounding=ROUND_CEILING))

def fceil(fr):
    return -((-fr.numerator) // fr.denominator)

def dec(fr):
    return Decimal(fr.numerator) / Decimal(fr.denominator)

us = [Fraction(1, 256), Fraction(1, 16), Fraction(1, 4), Fraction(39, 100),
      Fraction(1), Fraction(4), Fraction(16), Fraction(256),
      Fraction(65536), Fraction(100000000)]

def Ival(u):
    if u <= 4:
        return 64
    if u in (16, 256):
        return 256
    if u == 65536:
        return 1024
    return 4096

rs = set([0]) | set(range(1, 33))
for j in range(17, 33):
    for h in range(1, 12):
        rs.add(j * 2**h)
rs = sorted(rs)
C0 = S25 // 1024
Ls = [4, 6, 12, 64]
Jlist = [3, 4, 5, 8, 12, 16, 24, 32, 48, 63]
dens = [360, 10**6, 10**12]
out = []

def run(u, mode, m):
    I = Ival(u)
    U, V = u.numerator, u.denominator
    su = dec(u).sqrt()
    du = dec(u)
    Ps = []
    for r in rs:
        if r == 0:
            Ps.append(0)
            continue
        a = Decimal(r) / 2048
        ea = (a / 2).exp()
        cm1 = (ea + 1 / ea) / 2 - 1
        if mode == 'W':
            P = 2 * a * (Decimal(2 * m)).sqrt() + 16 * su * cm1
        else:
            ex = a.exp()
            sh = (ex - 1 / ex) / 2
            t1 = 16 * su * cm1
            t2 = 4 * m * du * (sh / a - 1)
            P = 2 * a * a / m + min(t1, t2)
        Ps.append(dceil(P * S25))
    pairs = list(zip(rs, Ps))
    A = [Q]; C = [Q]; F = [Q]
    if mode == 'T' and u <= 4:
        Dl = {}
        n = 0
        for i in range(1, I + 1):
            Dl[i] = Fraction(i * (i + 2), 2) - 4 * u - Fraction(i + 1, m)
            if Dl[i] <= 0:
                n = i
        g = {n: Fraction(0)}
        for j in range(n + 1, I + 1):
            g[j] = Dl[j]
        Rj = {}
        for j in range(n, I + 1):
            gd = dec(g[j])
            e = -min(m * gd / 2, Decimal(100))
            Rj[j] = Fraction(dceil(e.exp() * 10**40), 10**40)
        S = {n: Rj[n]}
    for i in range(1, I + 1):
        bx = None; br = 0
        ic = i * C0
        for r, P in pairs:
            X = ic * r - P
            if bx is None or X > bx:
                bx = X; br = r
        if br == 0:
            Ai = Q
        else:
            x = Decimal(bx) / Decimal(S25)
            t = min(x / 2, Decimal(80))
            val = (1 + Decimal(4 * i * br) / 2048).sqrt() * (-t).exp()
            Ai = min(Q, dceil(val * Q))
        A.append(Ai)
        if mode == 'W':
            k = Fraction(i * (i + 2), 2)
            d0 = k - m - 4 * u
            d = max(d0, k + Fraction(i * i, 5) + 2 * i - m - 20 * u)
            if d0 <= 0:
                Ci = Q
            else:
                Ci = min(Q, fceil(2 * u * C[i - 1] / d0))
            if d <= 0:
                Fi = Ai
            else:
                Fi = min(Ai, fceil(2 * u * F[i - 1] / d))
            C.append(Ci); F.append(Fi)
        else:
            if u > 4:
                Ci = Q
            elif i <= n:
                Ci = Q
            else:
                for j in S:
                    S[j] = S[j] * 2 * u / (g[i] - g[j])
                S[i] = Rj[i]
                tot = sum(S.values())
                Ci = min(Q, fceil(tot * Q))
            C.append(Ci); F.append(min(Ai, Ci))
        out.append("ROW %d %d %s %s %d %d %d %d %d %d" % (
            U, V, mode, m, i, br, bx, Ai, Ci, F[i]))
    seqs = {'A': A, 'C': C, 'F': F}
    p, q = U, V
    for L in Ls:
        N = 3 * L**3
        for Y in 'ACF':
            Yl = seqs[Y]
            first = [-1, -1, -1]
            for i in range(1, I + 1):
                y = Yl[i]; yp = Yl[i - 1]
                if mode == 'W':
                    den = q * (Q * Q - N * y * y)
                    if N * y * y >= Q * Q:
                        num = None
                    else:
                        num = m * N * y * y * q + 2 * p * N * y * yp
                else:
                    den = q * Q * Q
                    num = N * (y * y * q + 2 * p * m * y * yp)
                if Y == 'F' and (i - 1) in Jlist:
                    cv = -((-N * y * y) // Q)
                    if num is None:
                        ce = -1
                    else:
                        ce = -((-Q * num) // den)
                    out.append("TEST %d %d %s %s %d %d %d %d" % (
                        U, V, mode, m, L, i - 1, cv, ce))
                if num is not None:
                    for t, dd in enumerate(dens):
                        if first[t] < 0 and num * dd <= den:
                            first[t] = i - 1
            for t, dd in enumerate(dens):
                out.append("CUT %d %d %s %s %d %s %d %d" % (
                    U, V, mode, m, L, Y, dd, first[t]))

for mode, params in (('W', [0, 6, 8, 32]), ('T', [1, 2, 4])):
    for m in params:
        for u in us:
            run(u, mode, m)
sys.stdout.write("\n".join(out) + "\n")
