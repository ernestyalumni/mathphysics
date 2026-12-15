from fractions import Fraction as F
from math import ceil, floor, comb, factorial
import sys

def up(x):
    return ceil(x * 10**20)

def down(x):
    return floor(x * 10**20)

def up65(x):
    return F(ceil(x * 10**65), 10**65)

def mul(p, r):
    o = [F(0)] * (len(p) + len(r) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(r):
            o[i + j] += x * y
    return o

def bern(c, m):
    return [sum(F(comb(i, k), comb(m, k)) * c[k] for k in range(min(i, len(c) - 1) + 1)) for i in range(m + 1)]

def ev1(p):
    return sum(p)

def taylor(d, n):
    x = F(-1, d)
    return sum(x**k / factorial(k) for k in range(n + 1))

Q = 10**45
IL = [0, 1, 3, 10, 20, 30, 40, 50, 75, 100, 200, 300, 500, 750, 1000, 1250, 1500, 2000, 2500, 3000, 3500, 4000, 4500, 5000, 6000, 7500, 10000]
W = {0: 1, 4: 6, 6: 8, 8: 111, 10: 120, 12: 532, 14: 120, 16: 111, 18: 8, 20: 6, 24: 1}
E45 = (taylor(45, 10), taylor(45, 9))
E80 = (taylor(80, 10), taylor(80, 9))

rows = {}
for line in open(sys.argv[1]).read().split("\n"):
    t = line.split()
    assert len(t)==14
    Ns = t[0]
    q = int(t[1])
    L, U, K, J = (F(z) for z in t[2:6])
    Araw = int(t[6])
    h = [int(z) for z in t[7:14]]
    assert (Ns,q) not in rows
    rows[(Ns, q)] = (L, U, K, J, Araw, h)

data = {}
for (Ns, q), (L, U, K, J, Araw, h) in rows.items():
    A = F(Araw, Q)
    r = [min(F(1), F(1 + hi, Q)) for hi in h]
    a = K / U
    b = J / L
    mu = min(F(1), b / (12 * q * q))
    delta = sum((i + 1)**2 * r[i]**q for i in range(1, 6)) + A * r[6]**(q - 1)
    pw = {}
    def P(i, e):
        k = (i, e)
        if k not in pw:
            pw[k] = r[i]**e
        return pw[k]
    Hc = {}
    tot = F(0)
    for j in range(q):
        l = min(j, q - j)
        if l not in Hc:
            m = q - l
            s = F(0)
            for i in range(6):
                for u in (i - 1, i + 1):
                    if u >= 0:
                        s += F((i + 1) * (u + 1), 8) * P(i, m) * P(u, l)
            s += A * P(6, m - 1) * P(5, l) / 4
            Hc[l] = s
        tot += Hc[l]
    g = min(F(1), tot / (q * (1 - delta))) if delta < 1 else F(1)
    print("constants", Ns, q, up(mu), up(g))
    per = {}
    for i in IL:
        s = F(i, 100000)
        Y = s * s
        x = q * s
        x2 = x * x
        term = F(1)
        Cs = F(0)
        Hh = F(0)
        for j in range(0, 124):
            if j > 0:
                term = term * x / j
            if j <= 120 and j % 2 == 0:
                Cs += term
            elif j <= 121 and j % 2 == 1:
                Hh += term
            if j == 122:
                tc = term
            if j == 123:
                th = term
        dc = 1 - x2 / (123 * 124)
        dh = 1 - x2 / (124 * 125)
        if dc <= 0 or dh <= 0:
            continue
        C = up65(Cs + tc / dc)
        Hs = up65(Hh + th / dh)
        R = sum(w * C**(24 - j) * Hs**j for j, w in W.items()) - 1 - 12 * x2
        D = 24 * (C - 1 - x2 / 2)
        T0 = mu * R
        T1 = mu * (g * R + (1 - g) * D)
        per[i] = (Y, T0, T1)
        print("error", Ns, q, i, up(T0), up(T1))
    data[(Ns, q)] = (a, b, per)

for (Ns, q), (a, b, per) in data.items():
    if (Ns, 2 * q) not in data:
        continue
    L1, U1 = rows[(Ns, q)][0], rows[(Ns, q)][1]
    L2, U2 = rows[(Ns, 2 * q)][0], rows[(Ns, 2 * q)][1]
    a2, b2, per2 = data[(Ns, 2 * q)]
    u0 = L2 / U1**2
    u1 = U2 / L1**2
    for i in IL:
        if i not in per or i not in per2:
            continue
        Y, Ta, Tb = per[i]
        Y2, Ua, Ub = per2[i]
        for j in (0, 1):
            Tq = (Ta, Tb)[j]
            T2q = (Ua, Ub)[j]
            lq = [F(1), a * Y, (a * Y)**2 / 6]
            hq = [F(1), b * Y, Tq]
            l2 = [F(1), a2 * Y2, (a2 * Y2)**2 / 6]
            h2 = [F(1), b2 * Y2, T2q]
            n0, n1 = l2, h2
            d0 = mul(lq, lq)
            d1 = mul(hq, hq)
            try:
                p0 = u0 * ev1(n0) / ev1(d1)
                p1 = min(F(1), u1 * ev1(n1) / ev1(d0))
                bn0, bd1 = bern(n0, 4), bern(d1, 4)
                bn1, bd0 = bern(n1, 4), bern(d0, 4)
                z0 = u0 * min(x / y for x, y in zip(bn0, bd1))
                z1 = min(F(1), u1 * max(x / y for x, y in zip(bn1, bd0)))
            except ZeroDivisionError:
                raise
            c = 0
            if i != 0:
                e1 = [x - y for x, y in zip(d0, n1 + [F(0)] * (5 - len(n1)))][1:]
                e2 = [x - y for x, y in zip(d1, n0 + [F(0)] * (5 - len(n0)))][1:]
                if all(v > 0 for v in bern(e1, 3)):
                    c = 1
                elif all(v < 0 for v in bern(e2, 3)):
                    c = -1
            decs = []
            for E in (E45, E80):
                if z0 > E[0]:
                    decs.append(1)
                elif z1 < E[1]:
                    decs.append(-1)
                else:
                    decs.append(0)
            print("bound", Ns, q, i, j, down(p0), up(p1), down(z0), up(z1), decs[0], decs[1], c)
