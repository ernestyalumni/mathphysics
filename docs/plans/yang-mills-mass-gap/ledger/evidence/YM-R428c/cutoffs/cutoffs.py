"""Directed arithmetic for the K4d single-link rotor bounds. See design.md."""
from fractions import Fraction as Fr
from functools import cache
from math import isqrt
from pathlib import Path
import sys

Q, C, R, S = 10**24, 10**25, 10**40, 10**100
US = [Fr(i) for i in ("1/256", "1/16", "1/4", "39/100", "1",
                      "4", "16", "256", "65536", "100000000")]
SIZE = (4, 6, 12, 64)
CUTS = (3, 4, 5, 8, 12, 16, 24, 32, 48, 63)
DEN = (360, 10**6, 10**12)
GRID = sorted(set(range(33)) | {j << h for j in range(17, 33) for h in range(1, 12)})


def ceil(n, d=1):
    return -(-n // d)


def same(lo, hi):
    assert lo == hi, (lo, hi)
    return lo


def ceilroot(n, d):
    assert n >= 0 and d > 0
    return 0 if n == 0 else isqrt((n-1)//d) + 1


@cache
def positive_exp(x):
    """Endpoints in units of 1/S. Expand exp(x/128) then square seven times."""
    assert 0 <= x <= 100 and isinstance(x, Fr)
    if not x:
        return S, S
    a, b = x.numerator, 128*x.denominator
    f = g = lo = hi = S
    for j in range(1, 81):
        f = f*a//(j*b)
        g = ceil(g*a, j*b)
        lo += f
        hi += g
    # The terms after degree 80 have ratios below 1/2, tail <= term 80.
    hi += g
    for _ in range(7):
        lo, hi = lo*lo//S, ceil(hi*hi, S)
    return lo, hi


def sqbounds(q):
    v, w = q.numerator*S*S, q.denominator
    return isqrt(v//w), ceilroot(v, w)


def hyper(a):
    lo, hi = positive_exp(a)
    return ((lo + S*S//hi - 2*S)//2, ceil(hi + ceil(S*S, lo) - 2*S, 2),
            (lo - ceil(S*S, lo))//2, ceil(hi - S*S//hi, 2))


def costs(u, kind, m):
    table = [(0, 0)]
    for r in GRID[1:]:
        a = Fr(r, 2048)
        ch = hyper(a/2)[:2]
        sh = hyper(a)[2:]
        p = []
        for j in (0, 1):
            w = 16*sqbounds(u)[j]*ch[j]/Fr(S*S)
            if kind == "W":
                w += 2*a*sqbounds(Fr(2*m))[j]/S
            else:
                w = 2*a*a/m + min(w, 4*m*u*(sh[j]/(a*S)-1))
            p.append(ceil(C*w))
        table.append((r, same(*p)))
    return table


def rotate(i, table):
    # Integer comparison requires the slope denominator 1024 to divide C.
    assert C % 1024 == 0
    x, neg = max((i*r*(C//1024)-cost, -r) for r, cost in table)
    r = -neg
    lo, hi = positive_exp(min(Fr(80), Fr(x, 2*C)))
    val = Q*Q*S*S*(512+i*r)
    a = same(min(Q, ceilroot(val, 512*hi*hi)),
             min(Q, ceilroot(val, 512*lo*lo)))
    return r, x, a


def ball(i):
    return Fr(i*(i+2), 2)


def sylvester(previous, u, gap):
    return Q if gap <= 0 else min(Q, ceil(2*u*previous/gap))


def heat(u, b, end):
    if u > 4:
        return [Q]*(end+1)
    d = {i: ball(i)-4*u-Fr(i+1, b) for i in range(1, end+1)}
    n = max([0]+[i for i in d if d[i] <= 0])
    d[n] = Fr(0)
    out = [Q]*(n+1)
    res = [Fr(1)]
    for i in range(n+1, end+1):
        lo, hi = positive_exp(min(Fr(100), b*d[i]/2))
        res.append(Fr(same(ceil(S*R, hi), ceil(S*R, lo)), R))
        # Sum over possible starting levels. Each new denominator
        # depends on the starting level, not just on the ending level.
        total = Fr(0)
        for j in range(n, i+1):
            term = res[j-n]
            for ell in range(j+1, i+1):
                term *= 2*u/(d[ell]-d[j])
            total += term
        out.append(min(Q, ceil(Q*total)))
    return out


def costs_at(kind, m, u, n, y, i):
    a, b = y[i], y[i-1]
    v = n*a*a
    if kind == "W":
        if v >= Q*Q:
            return v, None
        return v, (m*v+2*u*n*a*b)/(Q*Q-v)
    return v, (v+2*u*m*n*a*b)/(Q*Q)


def run():
    for u in US:
        end = 64 if u <= 4 else 256 if u <= 256 else 1024 if u <= 65536 else 4096
        for kind, params in (("W", (0, 6, 8, 32)), ("T", (1, 2, 4))):
            for m in params:
                tag = (u.numerator, u.denominator, kind, m)
                a, c, f = [Q], [Q], [Q]
                if kind == "T":
                    c = heat(u, m, end)
                table = costs(u, kind, m)
                for i in range(1, end+1):
                    r, x, t = rotate(i, table)
                    a.append(t)
                    if kind == "W":
                        d = ball(i)-m-4*u
                        g = max(d, ball(i)+Fr(i*i, 5)+2*i-m-20*u)
                        c.append(sylvester(c[-1], u, d))
                        f.append(min(t, sylvester(f[-1], u, g)))
                    else:
                        f.append(min(t, c[i]))
                    assert 0 < f[-1] <= min(c[i], a[i]) <= Q
                    print("ROW", *tag, i, r, x, t, c[i], f[i])
                for l in SIZE:
                    n = 3*l**3
                    for cut in CUTS:
                        v, e = costs_at(kind, m, u, n, f, cut+1)
                        print("TEST", *tag, l, cut, ceil(v, Q), -1 if e is None else ceil(Q*e))
                    for code, arr in zip("ACF", (a, c, f)):
                        first = dict.fromkeys(DEN, -1)
                        for i in range(1, end+1):
                            v, e = costs_at(kind, m, u, n, arr, i)
                            if e is None:
                                continue
                            for den in DEN:
                                if first[den] < 0 and den*e <= 1:
                                    first[den] = i-1
                            if first[DEN[-1]] >= 0:
                                break
                        for den, i in first.items():
                            print("CUT", *tag, l, code, den, i)


def data(path):
    out = {}
    for line in path.read_text().splitlines():
        t, num, den, kind, m, *fields = line.split()
        i = {"ROW": 1, "TEST": 2, "CUT": 3}[t]
        key = (t, Fr(int(num), int(den)), kind, int(m),
               *(z if z in ("A", "C", "F") else int(z) for z in fields[:i]))
        assert key not in out
        out[key] = tuple(map(int, fields[i:]))
    return out


def verify(dst):
    d, b = (data(dst/f) for f in ("producer.txt", "independent.txt"))
    assert d.keys() == b.keys(), (list(d.keys()-b.keys())[:3], list(b.keys()-d.keys())[:3])
    for key in d:
        assert d[key] == b[key], (key, d[key], b[key])
    for k in ("ROW", "CUT", "TEST"):
        print("match", k, sum(x[0] == k for x in d))
    def cut(u, kind, m, l, code="F", den=10**6):
        return d["CUT", Fr(u), kind, m, l, code, den][0]
    for u in US:
        print("u", u, "L12 1e-6 A C F / W0 W6 W8 T1 T2 T4",
              *[",".join(str(cut(u, k, m, 12, code)) for code in "ACF")
                for k, m in (("W", 0), ("W", 6), ("W", 8), ("T", 1), ("T", 2), ("T", 4))])
    # Mutant tests compare to a matching blind record.
    changed = set()
    for key, values in b.items():
        t, u, k, m, *fields = key
        if t == "ROW":
            i, = fields
            r, x, a, c, f = values
            if ("half_tilt" not in changed and x > 0 and r > 0
                    and max(i*h*(C//2048)-c0 for h, c0 in costs(u, k, m)) != x):
                changed.add("half_tilt")
            if k == "W" and i > 1:
                prv = d["ROW", u, k, m, i-1][-1]
                if min(a, sylvester(prv, u, ball(i)-m-4*u)) != f:
                    changed.add("compensation")
        elif t == "TEST":
            l, j = fields
            a = d["ROW", u, k, m, j+1][-1]
            z = d["ROW", u, k, m, j][-1]
            v, e = values
            if v != ceil(l**3*a*a, Q):
                changed.add("links")
            if 3*l**3*a*a//Q != v:
                changed.add("round")
            if e >= 0 and a != z:
                _, bad = costs_at(k, m, u, 3*l**3, [a, a], 1)
                if bad is not None and ceil(Q*bad) != e:
                    changed.add("adjacent")
    assert len(changed) == 5, changed
    print("mutants", *sorted(changed))
    def gain(kind, code):
        return sum(1 for key, (j,) in ((key, v) for key, v in d.items() if key[0] == "CUT")
                   if key[2] == kind and key[1] <= (1 if kind == "W" else 4) and key[-2] == "F"
                   and j >= 0 and (d[key[:-2]+(code, key[-1])][0] not in range(j+1)))
    lo, hi = (cut(u, "W", 8, 12) for u in (65536, 10**8))
    print("P1", cut("1/4", "W", 6, 6), cut("1/4", "W", 6, 6, den=10**12))
    print("P2", cut("1/16", "W", 0, 12, den=360), d["TEST", Fr(1), "W", 6, 12, 5])
    print("P3", cut("1/4", "T", 4, 12), gain("T", "A"), gain("T", "C"))
    print("P4", gain("W", "C"), sum(1 for key, v in d.items() if key[0] == "CUT"
                                     and key[1:3] == (10**8, "W") and key[-2] == "C"
                                     and v[0] != -1), cut(10**8, "W", 8, 12, "A"))
    print("P5", lo, hi, 5*lo < hi < 10*lo)


if __name__ == "__main__":
    mode, dst = sys.argv[1:]
    if mode == "create":
        run()
    else:
        assert mode == "verify" and __debug__
        verify(Path(dst))
