import math
from fractions import Fraction as F

N = 64

def mul(p, r):
    out = [F(0)] * (N + 1)
    for i, x in enumerate(p):
        if x == 0:
            continue
        for j, y in enumerate(r):
            if i + j > N:
                break
            out[i + j] += x * y
    return out

u = [F(0)] * (N + 1)
u[1] = F(-8, 3)
u[2] = F(5, 18)
S = [F(0)] * (N + 1)
S[0] = F(1)
pw = [F(0)] * (N + 1)
pw[0] = F(1)
bk = F(1)
for k in range(1, N + 1):
    bk = bk * (F(1, 2) - (k - 1)) / k
    pw = mul(pw, u)
    for t in range(N + 1):
        S[t] += bk * pw[t]
Aser = [-x for x in S]
Aser[0] = F(0)

def params(i, e):
    if i == 0:
        a = b = F(4, 3)
    else:
        a = F(1, 24)
        b = F(9, 8)
    c = F(3 - e, 9)
    return a, b, c

def jseries(i, e):
    a, b, c = params(i, e)
    al = F(4, 3) - a
    be = F(4, 3) - b
    p1 = list(Aser)
    p1[1] -= al
    p2 = list(Aser)
    p2[1] -= be
    num = mul(p1, p2)
    d = [-x for x in Aser]
    d[0] = c
    r = [F(0)] * (N + 1)
    for n in range(N + 1):
        s = num[n]
        for j in range(1, n + 1):
            s -= d[j] * r[n - j]
        r[n] = s / d[0]
    return [6 * (Aser[n] + r[n]) for n in range(N + 1)]

q = F(71, 840)
SC = 10 ** 70

def Aup(w):
    rad = 1 - F(8, 3) * w + F(5, 18) * w * w
    s = math.isqrt(math.floor(rad * 10 ** 140))
    return 1 - F(s, SC)

def Jval(i, e, w):
    a, b, c = params(i, e)
    A = Aup(w)
    return 6 * (A + (A - (F(4, 3) - a) * w) * (A - (F(4, 3) - b) * w) / (c - A))

Ts = set(F(k, 1000) for k in range(1, 201))
for d in (256, 128, 64, 32, 16, 8, 10000, 100000):
    Ts.add(F(1, d))
Ts = sorted(Ts)

for e in (0, 1):
    P = F(0)
    for m, w in ((9, F(3, 2)), (13, F(9, 2)), (16, F(1, 4))):
        P += F(abs(m * (12 - m))) * w / (36 * (m - 6) * (m - 6 - e))
    print("slope", e, P.numerator, P.denominator)
    for i in (0, 1):
        J = jseries(i, e)
        for n in range(1, N + 1):
            print("series", i, e, n, J[n].numerator, J[n].denominator)
        a, b, c = params(i, e)
        for T in Ts:
            h, k = T.numerator, T.denominator
            if Aup(T) >= c or P * T * T >= 1:
                print("unsafe", i, e, h, k)
                continue
            G = ((Jval(i, e, T) + Jval(i, e, -T)) / 2 - J[2] * T * T) / T ** 4
            C = (G + q * P) / (1 - P * T * T)
            lo = 6 - q * T * T - C * T ** 4
            hi = 6 - q * T * T + C * T ** 4
            if (e == 0 and C * T * T < q) or (e == 1 and q * T * T + C * T ** 4 < 1):
                f = 1
            else:
                f = 0
            print("test", i, e, h, k, math.ceil(G * 10 ** 16), math.ceil(C * 10 ** 16),
                  math.floor(lo * 10 ** 20), math.ceil(hi * 10 ** 20), f)
