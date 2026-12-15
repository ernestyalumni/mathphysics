"""Exact costs for the registered SU(2) all-spin comparison at period two."""
from collections import namedtuple
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import sys
from geometry import charpoly, torus

SCALE = 10**15
GRID = [0, 100, 200, 300, 370, 395, 396, 400, 450, 500, 550, 600, 650, 700, 750]
Family = namedtuple("Family", "F H sectors")
Bound = namedtuple("Bound", "D0 D1 LL LH HH total low high")


def h(b):
    return b*(48+b*b)/(192+12*b*b)


def determinant(L, x, bits):
    # det(I-x B)=(1-x^2)^(2V) (1+5x^2)^V p(x/(1+5x^2)).
    n = L**3
    c = charpoly(L, bits)
    a, b = 1-x*x, 1+5*x*x
    y = x/b
    p, dp = Q(0), Q(0)
    for z in reversed(c):
        dp, p = y*dp+p, y*p+z
    det = a**(2*n)*b**n*p
    assert det > 0
    d_log = -4*n*x/a + 10*n*x/b + (1-5*x*x)*dp/(b*b*p)
    z = 1/det**2
    return z, -2*x*z*d_log


def families(L, x):
    graph = torus(L)
    signed = [determinant(L, x, b) for b in range(4)]
    f = signed[0][0]-1
    h1 = signed[0][1]
    sectors = tuple(sum((-1)**((w & i).bit_count())*signed[w.bit_count()][0]
                        for w in range(8))/8 - int(i == 0) for i in range(8))
    base = 4*x**graph.g
    low = tuple(base*graph.counts[i] for i in range(8))
    rest = tuple(v-y for v, y in zip(sectors, low))
    all_states = Family(f, h1, sectors)
    shortest = Family(sum(low), graph.g*sum(low), low)
    remaining = Family(f-shortest.F, h1-shortest.H, rest)
    for a in [all_states, shortest, remaining]:
        assert sum(a.sectors) == a.F and min(a.sectors) >= 0 and a.H >= graph.g*a.F
    return all_states, shortest, remaining


def pair(E, a, b, r, flux=True, same_cap=None):
    T = sum(z*y for z, y in zip(a.sectors, b.sectors)) if flux else a.F*b.F
    B = min(T, (a.H*b.F + a.F*b.H + 12*a.F*b.F)/E)
    J = min(B, a.H*b.F/E, b.H*a.F/E)
    if same_cap is not None:
        J = min(J, same_cap)
    assert 0 <= J <= B <= T
    return (T-B)*r**4 + (B-J)*r**2 + J


def shortest_pair(graph, x, r, u):
    v = Q(0)
    for (i, j, q), n in graph.pairs.items():
        cap = (1+3*u**i)*(1+3*u**j)
        if q:
            cap = min(cap, 16*r**(2*q))
        v += n*cap
    return v*x**(2*graph.g)


@lru_cache(None)
def bound(L, m):
    graph = torus(L)
    beta = Q(m, 1000)
    x, r = h(beta), h(4*beta)
    u = r*4*beta/6
    assert 0 <= 5*x < 1 and 0 <= r <= 1 and 0 <= u <= 1
    total, low, high = families(L, x)
    d0 = 2*pair(graph.E, total, total, r, False)
    ll = shortest_pair(graph, x, r, u)
    lh = 2*pair(graph.E, low, high, r, same_cap=4*x**graph.g*high.F)
    hh = pair(graph.E, high, high, r)
    d1 = 2*(ll+lh+hh)
    assert 0 <= d0 <= 2*total.F**2 and 0 <= d1 <= 2*total.F**2
    assert ll <= low.F**2 and lh <= 2*low.F*high.F and hh <= high.F**2
    return Bound(d0, d1, ll, lh, hh, total, low, high)


def bracket(x):
    v = x*SCALE
    lo = int(v)
    return lo, lo+int(v != lo)


def edge(L, method, den):
    def ok(m):
        return bound(L, m)[method]*den < 1
    a, b = 0, 751
    while b-a > 1:
        mid = (a+b)//2
        if ok(mid):
            a = mid
        else:
            b = mid
    assert ok(a) and (b > 750 or not ok(b))
    return a


def main(outdir):
    assert __debug__
    dst = Path(outdir)
    assert 2*bound(4, 395).total.F**2*45 < 1 <= 2*bound(4, 396).total.F**2*45
    with (dst/"producer.txt").open("w") as report, (dst/"rational.tsv").open("w") as book:
        print("L", "m", "name", "hex_numerator", "hex_denominator", sep="\t", file=book)
        for L in (2, 4):
            graph = torus(L)
            print("geom", L, *(graph.counts[f] for f in range(8)), file=report)
            print("pairs", L, sorted(graph.pairs.items()))
            points = set(GRID)
            for k in (0, 1):
                for den in (80, 45):
                    m = edge(L, k, den)
                    print("edge", L, k, den, m, file=report)
                    print("edge", L, k, den, m, bracket(bound(L, m)[k]),
                          bracket(bound(L, m+1)[k]) if m < 750 else None)
                    points.add(m)
                    if m < 750:
                        points.add(m+1)
            prev = None
            for m in sorted(points):
                data = bound(L, m)
                if prev is not None:
                    assert all(a <= b for a, b in zip(prev[:5], data[:5]))
                prev = data
                a = data.total
                fields = (a.F, a.H, *a.sectors, *data[:5])
                if m in GRID:
                    print("row", L, m, *(bracket(x)[0] for x in fields), file=report)
                for name, v in zip(["F", "H", *range(8), *Bound._fields[:5]], fields):
                    print(L, m, name, hex(v.numerator), hex(v.denominator), sep="\t", file=book)
                if m in [300, 395, 400, 450, 500, 550, 650]:
                    print("display only", L, m, *(f"{float(x):.9g}" for x in data[:5]))
    print("predictions", bound(4,450).D0*45 < 1, bound(4,500).D1*45 < 1,
          bound(4,450).D1*80 < 1, bound(4,650).D1*45 >= 1, bound(2,300).D1*45 < 1)


if __name__ == "__main__":
    main(sys.argv[1])
