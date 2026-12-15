import sys
from decimal import Decimal, getcontext, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from math import comb
from operator import mul

getcontext().prec = 160
Q = 10**24
QD = Decimal(Q)
M = 32
M1 = M + 1

def cdiv(a, b):
    return -((-a) // b)

def dceil(d):
    return int((d * QD).to_integral_value(rounding=ROUND_CEILING))

def dfloor(d):
    return int((d * QD).to_integral_value(rounding=ROUND_FLOOR))

def D(fr):
    fr = Fraction(fr)
    return Decimal(fr.numerator) / Decimal(fr.denominator)

bc = {}
def bes(x, nmax):
    key = (x, nmax)
    if key in bc:
        return bc[key]
    h = x / 2
    q = h * h
    eps = Decimal(10) ** -130
    half = Decimal("0.5")
    res = []
    t0 = Decimal(1)
    for n in range(nmax + 1):
        if n > 0:
            t0 = t0 * h / n
        if t0 == 0:
            res.append(Decimal(0))
            continue
        term = t0
        sm = t0
        k = 0
        while True:
            ratio = q / ((k + 1) * (k + 1 + n))
            term = term * ratio
            sm += term
            k += 1
            if ratio < half and term < sm * eps:
                break
        res.append(sm)
    bc[key] = res
    return res

qp = {}
def qpow(k):
    if k not in qp:
        qp[k] = Q**k
    return qp[k]

def up_root(num, den, k):
    """smallest integer n with n^k*den >= num*Q^k  (n/Q = up((num/den)^(1/k)))"""
    target = num * qpow(k)
    y = ((Decimal(num) / Decimal(den)).ln() / k).exp()
    n = max(1, dceil(y))
    while n**k * den < target:
        n += 1
    while n > 1 and (n - 1)**k * den >= target:
        n -= 1
    return n

def buildU(G, wn, wd, bn, bd, c):
    U = [[0] * M1 for _ in range(M1)]
    w2 = wd * wd
    Dd = Q * bd * bd
    for i in range(M1):
        for j in range(i, M1):
            base = G[i][j] * wn[i] * wn[j]
            P = c * bn[i] * bn[j]
            if P >= Dd:
                u = cdiv(base, w2)
            else:
                u = cdiv(base * P, w2 * Dd)
            U[i][j] = u
            U[j][i] = u
    return U

def run_W(U, r):
    h = [Q] * M1
    for _ in range(96):
        new = h[:]
        for i in range(M1):
            d = r - U[i][i]
            if d > 0:
                S = sum(map(mul, U[i], h)) - U[i][i] * h[i]
                v = cdiv(S, d)
                if v < h[i]:
                    new[i] = v
        h = new
    return h, h[:]

def run_T(U, p):
    n = p // 2
    prev = [Q] * M1
    cur = prev
    for l in range(1, n + 1):
        cur = [min(Q, cdiv(sum(map(mul, U[i], prev)), Q)) for i in range(M1)]
        if cur == prev:
            return cur[:], cur[:]
        if l == n - 1:
            Dv = cur[:]
        prev = cur
    return cur[:], Dv

cases = []
for k in range(11):
    t = Fraction(2**k)
    for u in (Fraction(1, 16), Fraction(1, 4), Fraction(1), Fraction(4)):
        cases.append((t, u / t, int(4 * t)))
t6 = Fraction(23898, 10000)
for s in (Fraction(0), Fraction(1, 100), Fraction(1, 25), t6):
    cases.append((t6, s, 6))
for tt, p in ((Fraction(24734, 10000), 8), (Fraction(13, 5), 16), (Fraction(3), 32), (Fraction(4), 64)):
    cases.append((tt, tt, p))

out = []
ap = out.append
dens = (360, 10**6, 10**12)

for ID, (t, s, p) in enumerate(cases):
    It = bes(D(t), M + 1)
    a = [dceil(It[i + 1] / It[1]) for i in range(M1)]
    X = cdiv(a[1]**p, Q**(p - 1))
    z = [up_root(a[i], Q, 2) for i in range(M1)]
    xs = D(4 * s)
    c = dceil((16 * D(s)).exp())
    r8 = dfloor((-Decimal(8) / D(t)).exp())
    I = bes(xs, 2 * M)
    G = [[0] * M1 for _ in range(M1)]
    for i in range(M):
        for j in range(M):
            G[i][j] = dceil(I[abs(i - j)] - I[i + j + 2])
        g = dceil(sum(I[k] for k in range(M - i, M + i + 2)))
        G[i][M] = g
        G[M][i] = g
    G[M][M] = dceil(xs.exp())
    for i in range(M1):
        ap("A %d %d %d %d %d %d %d" % (ID, i, a[i], z[i], X, c, r8))
    for i in range(M1):
        for j in range(i, M1):
            ap("G %d %d %d %d" % (ID, i, j, G[i][j]))

    # W data
    bnW = []
    for i in range(M1):
        q, l = divmod(i, 5)
        bnW.append(a[q]**(5 - l) * a[q + 1]**l)
    wnW = z
    # T data
    y = [up_root(i + 1, 1, p) for i in range(M)]
    y.append(up_root((M + 1)**2 * (Q + X) * Q**2, (Q - X)**3, 2 * p))
    wnT = [z[i] * y[i] for i in range(M1)]
    if 4 * X < Q:
        bnT = [up_root(comb(i + 4, 4) * (4 * X)**i * Q**5, Q**i * (Q - 4 * X)**5, p)
               for i in range(M1)]
    else:
        bnT = [Q] * M1

    for v in (0, 1):
        if v == 0:
            UW = buildU(G, wnW, Q, [1] * M1, 1, c)
            UT = buildU(G, wnT, Q * Q, [1] * M1, 1, c)
        else:
            UW = buildU(G, wnW, Q, bnW, Q**5, c)
            UT = buildU(G, wnT, Q * Q, bnT, Q, c)
        for mode in ("W0", "W8", "T"):
            if mode == "T":
                U = UT
                H, Dv = run_T(U, p)
            else:
                U = UW
                H, Dv = run_W(U, Q if mode == "W0" else r8)
            for i in range(M1):
                for j in range(i, M1):
                    ap("U %d %d %s %d %d %d" % (ID, v, mode, i, j, U[i][j]))
            for i in range(M1):
                ap("F %d %d %s %d %d %d" % (ID, v, mode, i, H[i], Dv[i]))
            # sums
            sumH2 = [0] * M1
            for J in range(M1):
                sumH2[J] = sum(H[i] * H[i] for i in range(J + 1, M1))
            SC = []
            for J in range(M):
                tot = 0
                for i in range(J + 1):
                    Ui = U[i]
                    Hi = H[i]
                    Di = Dv[i]
                    for j in range(J + 1, M1):
                        m1 = Hi * Dv[j]
                        m2 = Di * H[j]
                        tot += Ui[j] * (m1 if m1 < m2 else m2)
                SC.append(tot)
            if mode == "W8":
                r = Fraction(r8, Q)
            else:
                r = Fraction(1)
            for L in (6, 12):
                N = 3 * L**3
                es = []
                for J in range(M):
                    v0n = N * sumH2[J]
                    v0 = Fraction(v0n, Q * Q)
                    Cn = N * SC[J]
                    C = Fraction(Cn, Q**3)
                    if mode == "T":
                        e = min(Fraction(1), p * v0, v0 + p * C)
                    else:
                        if v0 < 1:
                            yy = min(v0, ((1 - r) * v0 * v0 / 4 + C) / ((1 - v0) * r))
                            e = t * yy / (1 - yy)
                        else:
                            e = None
                    es.append(e)
                    if e is None:
                        ec = -1
                    else:
                        ec = cdiv(Q * e.numerator, e.denominator)
                    ap("R %d %d %s %d %d %d %d %d" % (ID, v, mode, L, J,
                                                      cdiv(v0n, Q), cdiv(Cn, Q * Q), ec))
                for d in dens:
                    ans = -1
                    lim = Fraction(1, d)
                    for J in range(M):
                        if es[J] is not None and es[J] <= lim:
                            ans = J
                            break
                    ap("K %d %d %s %d %d %d" % (ID, v, mode, L, d, ans))

sys.stdout.write("\n".join(out) + "\n")
