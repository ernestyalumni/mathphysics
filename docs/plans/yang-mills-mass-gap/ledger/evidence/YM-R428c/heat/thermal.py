import sys
import array
from fractions import Fraction
from collections import Counter
from math import comb

U = 10 ** 18
Z = 10 ** 24
P = 10 ** 52
D = P // Z
PS = (1, 2, 4, 8, 16, 64, 256)
MULT = (1, 1, 2, 3)
ZU = Z // U  # 10**6

_ecache = {}


def cdiv(a, b):
    return -((-a) // b)


def efun(t):
    """Return (floor, ceil) of Z*exp(-t/U) for exact integer t (units 1/U)."""
    if t < 0:
        raise ValueError("negative exponent argument")
    if t == 0:
        return Z, Z
    if t >= 60 * U:
        return 0, 1
    r = _ecache.get(t)
    if r is not None:
        return r
    den = 64 * U
    term = P
    s = P
    for n in range(1, 64):
        term = term * t // (den * n)
        s += term
    lo = s
    hi = s + 220
    rlo = (P * P) // hi
    rhi = cdiv(P * P, lo)
    for _ in range(6):
        rlo = (rlo * rlo) // P
        rhi = cdiv(rhi * rhi, P)
    f1, f2 = rlo // D, rhi // D
    c1, c2 = cdiv(rlo, D), cdiv(rhi, D)
    if f1 != f2 or c1 != c2:
        raise ArithmeticError("exponential bounds do not pin floor/ceil")
    r = (f1, c1)
    _ecache[t] = r
    return r


def read_rows(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if f:
                rows.append(f)
    return rows


def load_true(path):
    out = {}
    for f in read_rows(path):
        c = Fraction(f[0])
        v = [int(x) for x in f[1:9]]
        st = [(v[0], v[1]), (v[2], v[3]), (v[4], v[5]), (v[6], v[7])]
        for lo, hi in st:
            if lo > hi:
                raise ValueError("bad true interval")
        out[c] = st
    return out


def load_trials(path):
    out = []
    for f in read_rows(path):
        c = Fraction(f[0])
        v = [int(x) for x in f[4:12]]
        st = [(v[0], v[1]), (v[2], v[3]), (v[4], v[5]), (v[6], v[7])]
        for lo, hi in st:
            if lo > hi:
                raise ValueError("bad trial interval")
        out.append((c, f[1], f[2], f[3], st))
    return out


def load_gamma(path):
    out = {}
    for f in read_rows(path):
        a, b, E, g, h = (int(x) for x in f[:5])
        if b <= 0 or h <= 0:
            raise ValueError("bad gamma row")
        val = Fraction(g, h) * U
        if val.denominator != 1:
            raise ValueError("gamma*U not integer")
        out.setdefault(Fraction(a, b), []).append((E, int(val)))
    return out


def load_counts(path):
    with open(path, "rb") as fh:
        data = fh.read()
    n = int.from_bytes(data[:8], "little")
    if (len(data) - 8) // 8 < n:
        raise ValueError("truncated word file")
    arr = array.array("Q")
    arr.frombytes(data[8:8 + 8 * n])
    if sys.byteorder == "big":
        arr.byteswap()
    tab = []
    for x in range(65536):
        s = 0
        for i in range(4):
            j = (x >> (4 * i)) & 15
            s += j * (j + 2)
        tab.append(s)
    cnt = Counter()
    for w in arr:
        k = (tab[w & 65535] + tab[(w >> 16) & 65535] + tab[(w >> 32) & 65535]) // 2
        if k >= 9:
            cnt[k] += 1
    return sorted(cnt.items())


def state_sum(st, idxs, b, p):
    slo = 0
    shi = 0
    for i in idxs:
        lo, hi = st[i]
        m = MULT[i]
        tlo = p * (lo - b)
        thi = p * (hi - b)
        slo += m * efun(thi)[0]
        shi += m * efun(tlo)[1]
    return slo, shi


def ratio(nlo, dhi, nhi, dlo):
    if dhi <= 0 or dlo <= 0 or nlo < 0 or nhi < 0:
        raise ValueError("nonpositive denominator")
    lo = (nlo * U) // dhi
    hi = min(U, cdiv(nhi * U, dlo))
    if lo > hi:
        raise ValueError("ill-formed interval")
    return lo, hi


def gap(st):
    lo = min(st[1][0], st[2][0], st[3][0]) - st[0][1]
    hi = min(st[1][1], st[2][1], st[3][1]) - st[0][0]
    return lo, hi


def main():
    truth = load_true(sys.argv[1])
    trials = load_trials(sys.argv[2])
    gam = load_gamma(sys.argv[3])
    counts = load_counts(sys.argv[4])
    comb_c = 50 * comb(37, 11)

    tcache = {}

    def free_T(c, p):
        key = (c, p)
        r = tcache.get(key)
        if r is not None:
            return r
        cu = c * U
        if cu.denominator != 1:
            raise ValueError("c*U not integer")
        cu = int(cu)
        b = truth[c][0][0]
        glist = gam.get(c, [])
        tlo = 0
        thi = 0
        for k, m in counts:
            tlo += m * efun(p * (k * U + 6 * cu - b))[0]
            e = k * U - 6 * cu
            for E, gu in glist:
                if E <= k and gu > e:
                    e = gu
            thi += m * efun(p * (e - b))[1]
        fup = efun(p * (53 * U - 6 * cu - b))[1]
        thi += cdiv(comb_c * fup, 49)
        r = (tlo, thi)
        tcache[key] = r
        return r

    out = []
    for c, fam, J, d, tr in trials:
        ts = truth[c]
        b = ts[0][0]
        bX = ts[1][0]
        tg = gap(ts)
        rg = gap(tr)
        dl = rg[0] - tg[1]
        dh = rg[1] - tg[0]
        if dl >= 0:
            alo, ahi = dl, dh
        elif dh <= 0:
            alo, ahi = -dh, -dl
        else:
            alo, ahi = 0, max(-dl, dh)
        d0lo = max(0, tr[0][0] - ts[0][1])
        d0hi = max(0, tr[0][1] - ts[0][0])
        for p in PS:
            w0lo = efun(p * d0hi)[0] // ZU
            w0hi = min(U, cdiv(efun(p * d0lo)[1], ZU))
            if w0lo > w0hi:
                raise ValueError("ill-formed W0")
            A_lo, A_hi = state_sum(ts, (0, 1, 2, 3), b, p)
            V_lo, V_hi = state_sum(tr, (0, 1, 2, 3), b, p)
            AX_lo, AX_hi = state_sum(ts, (1, 2, 3), bX, p)
            VX_lo, VX_hi = state_sum(tr, (1, 2, 3), bX, p)
            T_lo, T_hi = free_T(c, p)
            w7 = ratio(A_lo, A_lo + T_hi, A_hi, A_hi + T_lo)
            wb = ratio(V_lo, A_hi, V_hi, A_lo)
            w = ratio(V_lo, A_hi + T_hi, V_hi, A_lo + T_lo)
            wx = ratio(VX_lo, AX_hi, VX_hi, AX_lo)
            row = [str(c), fam, J, d, str(p), w0lo, w0hi,
                   w7[0], w7[1], wb[0], wb[1], w[0], w[1],
                   wx[0], wx[1], p * alo, p * ahi]
            out.append(" ".join(str(x) for x in row))
    sys.stdout.write("\n".join(out) + ("\n" if out else ""))


if __name__ == "__main__":
    main()
