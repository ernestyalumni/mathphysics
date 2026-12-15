import sys
from fractions import Fraction

Q = 10**45
T = 10**24
KMAX = 56
NU = KMAX + 2
PAIRS = [(4, 20400), (6, 22700), (8, 23700), (16, 26000), (32, 30000), (64, 40000),
         (6, 23898), (8, 24734), (2, 0), (2, 3520), (2, 5450), (2, 6000), (2, 10000),
         (2, 23898), (16, 40000), (64, 60000), (128, 80000)]
DS = (360, 1000000, 10000000000)


class Retry(Exception):
    pass


def need(cond):
    if not cond:
        raise Retry()


def cdiv(a, b):
    return -((-a) // b)


def bessel_enc(N, nu, P):
    """Enclosure (lo, hi), scaled by 2^P, of I_nu(N/10000) via positive Taylor series."""
    S = 1 << P
    L = S
    U = S
    for j in range(1, nu + 1):
        L = L * N // (20000 * j)
        U = cdiv(U * N, 20000 * j)
    sl = 0
    su = 0
    m = 0
    N2 = N * N
    while True:
        d = 4 * 10**8 * (m + 1) * (m + 1 + nu)
        # ratio of all later terms <= N2/d <= 1/2, so tail <= 2*t_m
        if U <= 1 and 2 * N2 <= d:
            break
        sl += L
        su += U
        L = L * N2 // d
        U = cdiv(U * N2, d)
        m += 1
    return sl, su + 2 * U


def exp_enc(N, P):
    S = 1 << P
    L = S
    U = S
    sl = 0
    su = 0
    m = 0
    while True:
        d = 10000 * (m + 1)
        if U <= 1 and 2 * N <= d:
            break
        sl += L
        su += U
        L = L * N // d
        U = cdiv(U * N, d)
        m += 1
    return sl, su + 2 * U


def compute_n(n, P):
    """Return list of (h,u,v,z) for k=0..KMAX."""
    if n == 0:
        return [(Q if k == 0 else 0, 0, 0, Q) for k in range(KMAX + 1)]
    S = 1 << P
    I = [None] + [bessel_enc(n, nu, P) for nu in range(1, NU + 1)]
    J = [None] + [bessel_enc(5 * n, nu, P) for nu in range(1, NU + 1)]
    El, Eu = exp_enc(n, P)
    L1, U1 = I[1]
    JL1, JU1 = J[1]
    need(L1 > 0 and JL1 > 0 and El > 0)
    out = []
    cumL = 0
    cumU = 0
    for k in range(KMAX + 1):
        # h
        if k == 0:
            h = Q
        else:
            lo = Q * I[k + 1][0] // U1
            hi = Q * I[k + 1][1] // L1
            need(lo == hi)
            h = lo
        # u
        w2 = (k + 1) ** 2
        cumL += w2 * I[k + 1][0]
        cumU += w2 * I[k + 1][1]
        nlo = El * n - 20000 * cumU
        nhi = Eu * n - 20000 * cumL
        need(nlo > 0)
        ulo = cdiv(Q * nlo, 20000 * U1)
        uhi = cdiv(Q * nhi, 20000 * L1)
        need(ulo == uhi and ulo >= 1)
        u = ulo
        # v
        need(J[k + 2][0] > 0)
        vlo = cdiv(Q * J[k + 2][0], JU1)
        vhi = cdiv(Q * J[k + 2][1], JL1)
        need(vlo == vhi and vlo >= 1)
        v = vlo
        # z = exp(b) * 2 I1 / b
        zlo = cdiv(Q * El * 20000 * L1, n * S * S)
        zhi = cdiv(Q * Eu * 20000 * U1, n * S * S)
        need(zlo == zhi)
        z = zlo
        out.append((h, u, v, z))
    return out


cache = {}


def get_n(n):
    if n in cache:
        return cache[n]
    P = 600
    while True:
        try:
            res = compute_n(n, P)
            break
        except Retry:
            P *= 2
            if P > 20000:
                raise
    cache[n] = res
    return res


def ceilf(fr):
    return -((-fr.numerator) // fr.denominator)


def main():
    out = []
    for p, n in PAIRS:
        data = get_n(n)
        Fs = []
        Hs = []
        Js = []
        for k in range(KMAX + 1):
            h, u, v, z = data[k]
            A = Fraction(u, Q)
            B = Fraction(v, Q)
            C = Fraction(z, Q)
            D = (k + 1) * (k + 2) * (2 * k + 3) // 6
            R = Fraction(D - 1, Q) if n > 0 else Fraction(0)
            g = C * (A + R)
            y = 48 * p**4 * A * B * B
            x = 3 * (2 * p) ** 3 * A * B * B
            F = y / (1 - y) if y < 1 else None
            if g < 1:
                H = 96 * p**4 * (A + R)
                w = min(Fraction(1), (B + (1 + g) ** 5 - 1) / (1 - g) ** 5)
                Jv = 96 * p**4 * (A * w * w + R)
            else:
                H = None
                Jv = None
            Fs.append(F)
            Hs.append(H)
            Js.append(Jv)
            cs = [ceilf(T * x)]
            for val in (F, H, Jv):
                cs.append(-1 if val is None else ceilf(T * val))
            out.append("row %d %d %d %d %d %d %d %d %d %d %d" %
                       (p, n, k, h, u, v, z, cs[0], cs[1], cs[2], cs[3]))
        for d in DS:
            lim = Fraction(1, d)
            ks = []
            for arr in (Fs, Hs, Js):
                sel = -1
                for k, val in enumerate(arr):
                    if val is not None and val <= lim:
                        sel = k
                        break
                ks.append(sel)
            out.append("sel %d %d %d %d %d %d" % (p, n, d, ks[0], ks[1], ks[2]))
    sys.stdout.write("\n".join(out) + "\n")


main()
