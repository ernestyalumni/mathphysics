#!/usr/bin/env python3
import sys, re, math
from fractions import Fraction as F

INT = re.compile(r'[+-]?[0-9]+')
UINT = re.compile(r'[0-9]+')
MS = (2, 4, 6, 8, 12, 16)
QS = (2, 4, 6, 8, 12, 16, 32, 64, 256, 1024, 16384, 1000000)
DS = (4, 2, 0, -2)
NW = {4: 1, 2: 3, 0: 6, -2: 3}
MM = {4: F(6), 2: F(13, 2), 0: F(6), -2: F(11, 2)}
HC = {0: 1, 4: 6, 6: 8, 8: 111, 10: 120, 12: 532, 14: 120, 16: 111, 18: 8, 20: 6, 24: 1}
JS = (0, 1, 2, 3, 4, 6, 8, 10, 12)
S20, S40, S65 = 10**20, 10**40, 10**65


def chk(c):
    if not c:
        raise SystemExit(2)


def up(v):
    return math.ceil(v * S20)


def down(v):
    return math.floor(v * S20)


def mask(v):
    return sum(1 << b for b in range(4) if v <= F(1, 10 ** (3 * (b + 1))))


_cs = {}


def CS(u):
    if u in _cs:
        return _cs[u]
    chk(u >= 0 and u * u < 123 * 124)
    t = F(1)
    c = s = F(0)
    tc = ts = None
    for k in range(124):
        if k:
            t = t * u / k
        if k <= 120 and k % 2 == 0:
            c += t
        if k <= 121 and k % 2 == 1:
            s += t
        if k == 122:
            tc = t
        if k == 123:
            ts = t
    c += tc / (1 - u * u / (123 * 124))
    s += ts / (1 - u * u / (124 * 125))
    r = (F(math.ceil(c * S65), S65), F(math.ceil(s * S65), S65))
    _cs[u] = r
    return r


_v = {}


def V(u):
    if u not in _v:
        C, S = CS(u)
        _v[u] = sum(h * S ** j * C ** (24 - j) for j, h in HC.items())
    return _v[u]


_dp = {}


def dp(v, q, upper):
    key = (v, q, upper)
    if key in _dp:
        return _dp[key]
    chk(0 <= v <= 1)
    if upper:
        def rnd(n, d): return -((-n) // d)
    else:
        def rnd(n, d): return n // d
    vi = rnd(v.numerator * S40, v.denominator)
    p = S40
    e = q
    while e:
        if e & 1:
            p = rnd(p * vi, S40)
        e >>= 1
        if e:
            vi = rnd(vi * vi, S40)
    r = F(p, S40)
    _dp[key] = r
    return r


_ch = {}


def cheb(x):
    if x not in _ch:
        T = [F(1), x]
        for _ in range(2, 13):
            T.append(2 * x * T[-1] - T[-2])
        _ch[x] = T
    return _ch[x]


def parse(arg):
    tk = arg.split()
    trace, modes = {}, {}
    p = 0
    while p < len(tk):
        kw = tk[p]
        if kw == 'trace':
            f = tk[p + 1:p + 7]
            chk(len(f) == 6 and all(INT.fullmatch(x) for x in f))
            N, m, zlo, zhi, xl, xh = map(int, f)
            chk(m in MS)
            t = trace.setdefault(N, {'x': (xl, xh), 'm': {}})
            chk(t['x'] == (xl, xh) and m not in t['m'])
            t['m'][m] = (zlo, zhi)
            p += 7
        elif kw == 'mode':
            f = tk[p + 1:p + 6]
            chk(len(f) == 5 and INT.fullmatch(f[0]) and UINT.fullmatch(f[1])
                and all(INT.fullmatch(x) for x in f[2:]))
            N, i, d, L, U = map(int, f)
            chk(d in DS)
            dd = modes.setdefault((N, i), {})
            chk(d not in dd)
            dd[d] = (L, U)
            p += 6
        else:
            chk(False)
    chk(trace and modes)
    for key, dd in modes.items():
        chk(key[0] in trace and set(dd) == set(DS))
    return trace, modes


def run(arg):
    trace, modes = parse(arg)
    out = []
    for (N, i) in sorted(modes):
        tr = {m: (F(a, 10**24), F(b, 10**24)) for m, (a, b) in trace[N]['m'].items()}
        xl = F(trace[N]['x'][0], 10**24)
        xh = F(trace[N]['x'][1], 10**24)
        s = F(i, 100000)
        y = s * s
        z = 24 * s
        Cz, Sz = CS(z)
        P = Cz + Sz
        a, b, w, k, rl, rh = {}, {}, {}, {}, {}, {}
        for d in DS:
            L, U = modes[(N, i)][d]
            a[d] = 1 + y * F(L, S40 // 1)
            b[d] = 1 + y * F(U, S40)
            w[d] = 1 + y * MM[d] / 2
            chk(a[d] > 0 and b[d] > 0)
            k[d] = xh * xh * P if d == 4 else xh * P
            chk(0 < k[d] < 1)
        for d in DS:
            if d == 4:
                rl[d] = rh[d] = F(1)
            else:
                rl[d] = xl * a[d] / b[4]
                rh[d] = min(xh * P, xh * b[d] / a[4])
            chk(0 <= rl[d] <= rh[d] <= 1)
        # R values, independent of q and h
        Rv = {}
        for d in DS:
            r = a[d] / k[d]
            T = cheb(2 * r - 1)
            for j in JS:
                Rv[(d, 0, j)] = r ** j
                Rv[(d, 1, j)] = T[j]
        p4 = F(1713, 16) * (Cz - 1 - z * z / 2) / (576 * z * z) if z else F(0)
        J = 1 + y * (3 + p4)
        for q in QS:
            Al = sum(NW[d] * dp(rl[d], q, False) for d in DS)
            dh = {d: dp(rh[d], q, True) for d in DS}
            Ah = sum(NW[d] * dh[d] for d in DS)
            ms = [m for m in sorted(tr) if m <= q]
            chk(ms)
            base = dp(k[4] / a[4], 0, True)
            Th = Tc = None
            for m in ms:
                B = tr[m][1] - 1 - 12 * xl ** m
                v = B * dp(k[4] / a[4], q - m, True) / a[4] ** m
                x1 = v * V(m * s)
                x2 = v * P ** m
                Th = x1 if Th is None else min(Th, x1)
                Tc = x2 if Tc is None else min(Tc, x2)
            if q in tr:
                Tl = max(F(0), tr[q][0] - 1 - 12 * xh ** q) / (P * b[4]) ** q
            else:
                Tl = F(0)
            chk(Ah + Tl != 0 and Al + Th != 0 and Al + Tc != 0)
            tlo = Tl / (Ah + Tl)
            thi = Th / (Al + Th)
            ctrl = Tc / (Al + Tc)
            bare = 1 - dp(min(F(1), J / a[4]), q, True)
            out.append(f"tail {N} {i} {q} {down(tlo)} {up(thi)} {up(ctrl)} {down(bare)} {mask(thi)}")
            for h in (0, 1):
                for g in (0, 1):
                    for j in JS:
                        delta = {}
                        for d in DS:
                            c = w[d] if h == 0 else a[d]
                            chk(c != k[d])
                            D = (b[d] - c) / (c - k[d])
                            R = Rv[(d, g, j)]
                            chk(R * R + D != 0)
                            e = min((b[d] - c) / b[d], D / (R * R + D))
                            delta[d] = min(F(1), q * e)
                        W = sum(NW[d] * dh[d] * delta[d] for d in DS)
                        avg = min(F(1), W / Al)
                        full = min(F(1), (Th + W) / (Al + Th))
                        out.append(
                            f"loss {N} {i} {q} {h} {g} {j} {up(delta[4])} {up(avg)} {up(full)} "
                            f"{mask(delta[4])} {mask(avg)} {mask(full)}")
    return out


def main():
    try:
        chk(len(sys.argv) >= 2)
        out = run(open(sys.argv[1]).read())
    except SystemExit:
        raise
    except Exception:
        raise SystemExit(2)
    print("\n".join(out))


main()
