"""Certified scalar steps for the Wilson electric register. See design.md."""
from collections import Counter, defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import cache
from math import comb, factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/"cutoffs"))
from cutoffs import S, Q, ceil, same, positive_exp, ceilroot

M = 32
I = range(M+1)
DS = (360, 10**6, 10**12)
LS = (6, 12)


def cases():
    for k in range(11):
        t = F(1 << k)
        for u in (F(1, 16), F(1, 4), F(1), F(4)):
            yield t, u/t, int(4*t)
    t = F(23898, 10000)
    for s in (F(0), F(1, 100), F(1, 25), t):
        yield t, s, 6
    for t, p in ((F(24734, 10000), 8), (F(13, 5), 16), (F(3), 32), (F(4), 64)):
        yield t, t, p


def up(low, high):
    return same(ceil(low*Q, S), ceil(high*Q, S))


@cache
def electric(t):
    # Work down from a universal ratio interval. Retain an enclosure
    # for every factor and multiply in increasing order at scale S.
    a, b = t.numerator, t.denominator
    lo, hi = 0, S
    ratios = {}
    for j in range(2048, 0, -1):
        x = 2*(j+1)*b*S
        lo, hi = a*S*S//(x+a*hi), ceil(a*S*S, x+a*lo)
        if j <= M:
            ratios[j] = lo, hi
    lo = hi = S
    out = [Q]
    for j in range(1, M+1):
        x, y = ratios[j]
        lo, hi = lo*x//S, ceil(hi*y, S)
        out.append(up(lo, hi))
    return out


def bessel(n, x):
    assert 0 <= x <= 16
    if not x:
        return (0, 0) if n else (S, S)
    a, b = x.numerator, 2*x.denominator
    v, w = S*a**n, b**n*factorial(n)
    g = lo = v//w
    h = hi = ceil(v, w)
    for j in range(1, 151):
        d = b*b*j*(j+n)
        g, h = g*a*a//d, ceil(h*a*a, d)
        lo += g
        hi += h
    # Remaining positive tail smaller than the last included term.
    return lo, hi+h


@cache
def ladder(s):
    def rounded(lo, hi):
        # For s>0 the direct path makes each exact entry strictly
        # positive, also when its lower enclosure endpoint is zero.
        if s > 0 and 0 < hi*Q <= S:
            return 1
        return up(lo, hi)

    b = [bessel(i, 4*s) for i in range(2*M+1)]
    g = [[0 for _ in I] for _ in I]
    for i in range(M):
        for j in range(i, M):
            low, high = b[j-i]
            x, y = b[i+j+2]
            g[i][j] = g[j][i] = rounded(low-y, high-x)
        sums = [sum(b[k][a] for k in range(M-i, M+i+2)) for a in (0, 1)]
        g[M][i] = g[i][M] = rounded(*sums)
    g[M][M] = up(*positive_exp(4*s))
    return g


@cache
def nth(n, d, power):
    """Decimal seed only. Both integer-power inequalities are mandatory."""
    if power == 2:
        return ceilroot(n*Q*Q, d)
    assert n > 0 and d > 0
    with localcontext() as c:
        c.prec = 55
        z = int(Q*((Decimal(n)/Decimal(d)).ln()/power).exp())
    rhs = n*Q**power
    if z**power*d < rhs:
        z += 1
    assert (z-1)**power*d < rhs <= z**power*d
    return z


def matrix(a, z, x, c, g, p, thermal, star):
    if thermal:
        weights = [z[i]*nth(i+1, 1, p) for i in range(M)]
        weights.append(z[M]*nth((M+1)**2*(Q+x)*Q**2, (Q-x)**3, 2*p))
        den, factor = Q**2, Q
        if 4*x < Q:
            b = [nth(comb(i+4, 4)*(4*x)**i*Q**5, (Q-4*x)**5*Q**i, p) for i in I]
        else:
            b = [factor for _ in I]
    else:
        weights, den, factor = z, Q, Q**5
        b = [a[i//5]**(5-i%5)*a[i//5+1]**(i%5) for i in I]
    w = Q*factor**2
    return [[ceil(g[i][j]*weights[i]*weights[j]*(min(w, c*b[i]*b[j]) if star else w),
                  den**2*w) for j in I] for i in I]


def update(m, p, r):
    v = [Q]*(M+1)
    if r:
        for _ in range(96):
            v = [min(v[i], ceil(sum(row[j]*v[j] for j in I if j != i), r-row[i]))
                 if r > row[i] else v[i] for i, row in enumerate(m)]
        return v, v
    for _ in range(p//2):
        last = v
        v = [min(Q, ceil(sum(x*y for x, y in zip(row, last)), Q)) for row in m]
    return v, last


def records():
    for num, (t, s, p) in enumerate(cases()):
        a = electric(t)
        z = [ceilroot(Q*x, 1) for x in a]
        x = ceil(a[1]**p, Q**(p-1))
        c = up(*positive_exp(16*s))
        lo, hi = positive_exp(8/t)
        r8 = same(Q*S//hi, Q*S//lo)
        g = ladder(s)
        for i in I:
            yield ("A", num, i), (a[i], z[i], x, c, r8)
            for j in range(i, M+1):
                yield ("G", num, i, j), (g[i][j],)
        for star in (0, 1):
            for mode, r in (("W0", Q), ("W8", r8), ("T", 0)):
                pref = num, star, mode
                m = matrix(a, z, x, c, g, p, not r, star)
                h, d = update(m, p, r)
                for i in I:
                    yield ("F", *pref, i), (h[i], d[i])
                    for j in range(i, M+1):
                        yield ("U", *pref, i, j), (m[i][j],)
                for l in LS:
                    n = 3*l**3
                    best = dict.fromkeys(DS, -1)
                    for cut in range(M):
                        v = F(n*sum(x*x for x in h[cut+1:]), Q*Q)
                        cross = F(n*sum(m[i][j]*min(h[i]*d[j], h[j]*d[i])
                                        for i in range(cut+1) for j in range(cut+1, M+1)), Q**3)
                        if r and v >= 1:
                            error = None
                        elif r:
                            y = min(v, ((Q-r)*v*v/4+Q*cross)/((1-v)*r))
                            error = t*y/(1-y)
                        else:
                            error = min(1, p*v, v+p*cross)
                        yield ("R", *pref, l, cut), (ceil(Q*v), ceil(Q*cross),
                                                      -1 if error is None else ceil(Q*error))
                        if error is not None:
                            for den in DS:
                                if den*error <= 1 and best[den] < 0:
                                    best[den] = cut
                    for den in DS:
                        yield ("K", *pref, l, den), (best[den],)


def read(path):
    sizes = {"A": 5, "G": 1, "U": 1, "F": 2, "K": 1, "R": 3}
    with path.open() as stream:
        for line in stream:
            tag, *fields = line.split()
            n = sizes[tag]
            key = (tag, *(x if x in ("W0", "W8", "T") else int(x) for x in fields[:-n]))
            yield key, tuple(map(int, fields[-n:]))


def verify(dst):
    a, counts, decisions = {}, Counter(), {}
    for key, values in read(dst/"producer.txt"):
        assert key not in a
        a[key] = values
        counts[key[0]] += 1
    for key, values in read(dst/"independent.txt"):
        expected = a.pop(key)
        assert values == expected, (key, values, expected)
        if key[0] in ("K", "R", "F") or key[1] == 25:
            decisions[key] = expected
    assert not a
    print("agreed", *sorted(counts.items()), sum(counts.values()))
    assert counts == {"A": 1716, "G": 29172, "U": 175032, "F": 10296,
                      "R": 19968, "K": 1872}
    def cap(idx, mode, l=6, star=1, den=10**6):
        return decisions["K", idx, star, mode, l, den][0]
    def triple(idx, l, flags):
        return ",".join(str(cap(idx, s, l, flags)) for s in ("W0", "W8", "T"))
    improved = defaultdict(int)
    for idx, (t, s, p) in enumerate(cases()):
        print(idx, t, s, p, "W0,W8,T", *(triple(idx, l, star)
                                         for l in LS for star in (0, 1)))
        for mode in ("W0", "W8", "T"):
            for l in LS:
                for den in DS:
                    one, two = [cap(idx, mode, l, star, den) for star in (0, 1)]
                    if one >= 0:
                        assert 0 <= two <= one
                    if two >= 0 and (one < 0 or two < one):
                        improved[mode] += 1
    print("P1", triple(33, 6, 1))
    print("P2", *(triple(i, 6, 1) for i in range(25, 42, 4)))
    print("P3", triple(47, 12, 1), triple(45, 12, 1))
    print("P4", sorted(improved.items()), *(cap(i, "W8") for i in range(27, 44, 4)))
    print("P5", triple(44, 12, 1))
    for l in LS:
        for mode in ("W0", "W8"):
            r = Q if mode == "W0" else None
            # At s=0, all nonzero surviving h must have a diagonal
            # at least r. Solely vacuum survives in W0.
            if r is None:
                _, hi = positive_exp(F(8)/list(cases())[44][0])
                r = Q*S//hi
            first = max(i for i in I if electric(list(cases())[44][0])[i] >= r)
            assert decisions["R", 44, 0, mode, l, first] == (0, 0, 0)
            if mode == "W0":
                assert first == 0
    t, s, p = list(cases())[25]
    # Faults are tested on records agreed with the independent reader.
    def val(*key):
        return decisions[key][0]
    assert val("G", 25, 0, 0) != up(*bessel(0, 4*s))
    i = 10
    a2 = val("A", 25, 2)
    _, z, _, c, _ = decisions["A", 25, i]
    single = ceil(val("G", 25, i, i)*z*z*min(Q**6, c*a2**5), Q**8)
    assert single != val("U", 25, 1, "W8", i, i)
    def missing():
        changed = set()
        for mode in ("W8", "T"):
            h = [val("F", 25, 1, mode, i) for i in I]
            def u(i, j):
                return val("U", 25, 1, mode, i, j)
            for k in range(M):
                v, cross, e = decisions["R", 25, 1, mode, 6, k]
                n = 3*6**3
                if mode == "T":
                    cc = ceil(n*sum(u(i, j)*h[i]*h[j] for i in range(k+1)
                                    for j in range(k+1, M+1)), Q**2)
                    if cc != cross:
                        changed.add("time")
                    if 0 < v+cross < e < Q:
                        changed.add("period")
                if v != ceil(n*sum(y*y for y in h[k+1:M]), Q):
                    changed.add("tail")
                if e == -1 and e*360 <= Q and cap(25, mode, 6, 1, 360) != k:
                    changed.add("sentinel")
        return changed
    bad = missing()
    assert bad == {"time", "period", "tail", "sentinel"}, bad
    print("mutants ladder endpoint", *sorted(bad))


if __name__ == "__main__":
    mode, dst = sys.argv[1:]
    assert __debug__
    if mode == "create":
        for k, v in records():
            print(*k, *v)
    else:
        assert mode == "verify"
        verify(Path(dst))
