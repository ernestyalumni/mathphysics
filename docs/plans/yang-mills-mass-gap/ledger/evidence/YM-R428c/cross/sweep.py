"""K5c5. Sufficient signs on closed intervals of the physical coupling."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from math import isqrt
from pathlib import Path
import sys


U = 10**16
DEPTH = 12
ROOT = Path(__file__).resolve().parents[1]
LEFT, L, R, END = F(18, 25), F(91, 100), F(97, 100), F(2)


def check(ok, what):
    if not ok:
        raise ValueError(what)


def coeffs():
    floorfile = ROOT/"floors/certified.txt"
    h = sha256(floorfile.read_bytes()).hexdigest()
    check(h+"  certified.txt" in (ROOT/"floors/portable.sha256").read_text().splitlines(),
          "K5c2 pin")
    gamma = {}
    for line in floorfile.read_text().splitlines():
        a, b, energy, g, d, n, m = map(int, line.split())
        if energy == 9:
            check(n > 0 and m > 0, "complement proof")
            gamma[F(a, b)] = F(g, d)
    matrix = {}
    for line in Path("products.txt").read_text().splitlines():
        k, tag, i, j, x = line.split()
        block = matrix.setdefault((int(k), tag), {})
        block[int(i), int(j)] = block[int(j), int(i)] = F(x)
    check(len(matrix) == 44 and all(len(t) == 49 for t in matrix.values()), "Gram entries")
    return gamma, matrix


def sqrt_up(x):
    check(x >= 0, "square norm")
    y = x*U**2
    i = isqrt(y.numerator//y.denominator)
    return F(i+int(i*i < y), U)


class Column:
    """Gram data of x, y, Ky, QMy for a fixed trial."""
    def __init__(self, gram, s):
        # Four-by-four matrix on the interpolated arguments.
        t = 1-s
        for i in range(4):
            for j in range(i, 4):
                if i == j == 0:
                    self.xx = gram[0, 0]
                elif i == 0:
                    q = t*gram[0, 2*j-1]+s*gram[0, 2*j]
                    setattr(self, ("", "xy", "xk", "xm")[j], q)
                else:
                    a, b = 2*i-1, 2*j-1
                    q = t*t*gram[a, b]+s*t*(gram[a+1, b]+gram[a, b+1])+s*s*gram[a+1, b+1]
                    setattr(self, "ykm"[i-1]+"ykm"[j-1], q)
        check(self.yy > 0, "trial norm")

    def value(self, c, z):
        return 2*self.xy-self.yk+c*self.ym+z*self.yy

    def sq(self, c, z):
        r = (self.xx+self.kk-2*self.xk+z*z*self.yy+c*c*self.mm
             +2*(c*(self.xm-self.km)+z*(self.xy-self.yk)+c*z*self.ym))
        check(r >= 0, "residual square")
        return r

    def ground(self, c, floor):
        a = 1+c*c*self.yy
        b = 6-c*c*self.value(c, 0)
        # Find the largest multiple of 1/U on the nonpositive side.
        disc = b*b+6*a*c*c
        s = sqrt_up(disc)
        j = ((s-b)*U)//(2*a)

        def polynomial(i):
            return a*i*i+b*i*U-3*c*c*U**2/2

        while polynomial(j) > 0:
            j -= 1
        check(j > 0 and polynomial(j+1) > 0, "positive quadratic root")
        t = F(j+int(polynomial(j) != 0), U)
        return F(j, U), t+c*c*self.sq(c, -t)/(floor+t)

    def partials(self, l, r, zl, zh, floor):
        max_sq = max(self.sq(q, z) for q in (l, r) for z in (zl, zh))
        err = sqrt_up(max_sq)/(floor-zh)
        width = err*(2*sqrt_up(self.yy)+err)
        zl, zh = max(0, self.yy-width), self.yy+width
        cl, ch = max(0, self.ym-6*width), self.ym+6*width
        check(zl <= zh and cl <= ch, "derivative enclosure")
        return zl, zh, cl, ch


class Chart:
    def __init__(self, k, gamma, matrices):
        self.k = k
        self.g = min(gamma[F(k, 8)], gamma[F(k+1, 8)])
        self.seeds = {s: matrices[k, s] for s in "GAET"}

    @lru_cache(maxsize=256)
    def column(self, s, q):
        check(0 <= 8*q-self.k <= 1, "chart range")
        return Column(self.seeds[s], 8*q-self.k)

    @lru_cache(maxsize=256)
    def energy(self, q):
        return self.column("G", q).ground(q, self.g)

    def margin(self, mode, l, r):
        el = self.energy(l)[0]
        eh = self.energy(r)[1]
        check(0 < el <= eh < 6 < self.g, "poles")
        zl, zh = 6-eh, 6-el

        def box(s, bot, top):
            col = self.column(s, r)
            low = self.column(s, l).value(l, bot)
            high = col.value(r, top)+col.sq(r, top)/(self.g-top)
            check(0 < low <= high, "resolvent range")
            return low, high

        ua, va = box("A", zl, zh)
        if mode == "R":
            return l*l*ua-eh-3*r*r/(2*zl)
        left = min(el-r*r*box(s, zl, zh)[1] for s in "ET")
        if mode == "L":
            return min(left, el+3*l*l/(2*zh)-r*r*va)
        check(mode == "M", "mode")
        _, vg = box("G", -eh, -el)
        mid = (l+r)/2
        zmin, _, _, cmax = self.column("G", mid).partials(l, r, -eh, -el, self.g)
        _, zmax, cmin, _ = self.column("A", mid).partials(l, r, zl, zh, self.g)
        dep = (3*r/el+2*r*vg+r*r*cmax)/(1+3*l*l/(2*eh*eh)+l*l*zmin)
        crit = dep*(1+3*r*r/(2*zl*zl)+r*r*zmax)+3*r/zl-2*l*ua-l*l*cmin
        return min(left, -crit)


def cells():
    gamma, matrices = coeffs()
    charts = {k: Chart(k, gamma, matrices) for k in range(5, 16)}
    cuts = sorted({LEFT, L, R, END} | {F(k, 8) for k in range(6, 16)})
    leaves = []
    points = []

    def visit(k, mode, low, high, depth):
        margin = (U*charts[k].margin(mode, low, high))//1
        if margin > 0 or depth >= DEPTH:
            leaves.append((k, mode, low, high, depth, margin))
        else:
            mid = (low+high)/2
            visit(k, mode, low, mid, depth+1)
            visit(k, mode, mid, high, depth+1)

    for low, high in zip(cuts, cuts[1:]):
        mode = "L" if high <= L else "R" if low >= R else "M"
        visit(int(low*8), mode, low, high, 0)

    def positive(mode, i):
        q = F(i, 10**6)
        k = int(8*q)
        value = (U*charts[k].margin(mode, q, q))//1
        points.append((k, mode, q, q, -1, value))
        return value > 0

    def endpoint(side):
        lo, hi = 910000, 970000
        while hi != lo+1:
            i = (lo+hi)//2
            if positive(side, i) == (side == "L"):
                lo = i
            else:
                hi = i
        x = lo if side == "L" else hi
        check(positive(side, x), ("endpoint sign", x, side))
        return x

    if all(a[-1] > 0 for a in leaves):
        low = endpoint("L")
        high = endpoint("R")
        check(low < high, "ordered bracket")
        print("crossing grid", low, high)
    with open("cells.txt", "w") as f, open("primary.txt", "w") as g:
        for row in leaves+points:
            print(*row[:-1], file=f)
            print(*row, file=g)
    print("leaves", len(leaves), "points", len(points))


def verify():
    for a, b in (("products", "other-products"), ("primary", "other-cells")):
        first = Path(a+".txt").read_text().splitlines()
        second = Path(b+".txt").read_text().splitlines()
        check(len(first) == len(second) and len(first) > 0, "length")
        for i, (x, y) in enumerate(zip(first, second)):
            check(x == y, ("difference", i, x, y))
        if a == "products":
            check(len(first) == 1232, "products")
        print(a, len(first), "matching")
    pos = LEFT
    depth_count = Counter()
    margins = {tag: [] for tag in "LMR"}
    failed, endpoints = [], {}
    for line in Path("other-cells.txt").read_text().splitlines():
        k, tag, a, b, dep, merit = line.split()
        k, a, b, dep, merit = int(k), F(a), F(b), int(dep), int(merit)
        check(F(k, 8) <= a <= b <= F(k+1, 8), "chart")
        if dep < 0:
            check(pos == END and a == b and tag in ("L", "R") and L <= a <= R, "bracket")
            endpoints[tag] = a, merit
        else:
            check(a == pos and a < b <= END and dep <= DEPTH, "exact cover")
            check((tag == "L" and b <= L) or (tag == "R" and a >= R) or
                  (tag == "M" and L <= a < b <= R), "required test")
            if merit <= 0:
                failed.append((a, b))
            pos = b
            depth_count[dep] += 1
            margins[tag].append(merit)
    check(pos == END, "final endpoint")
    print("depth counts", sorted(depth_count.items()))
    for mode in "LMR":
        print(mode, len(margins[mode]), "min units", min(margins[mode]))
    print("unresolved", len(failed), "first", failed[:4])
    if not failed:
        left, right = endpoints["L"], endpoints["R"]
        check(left[1] > 0 and right[1] > 0 and left[0] < right[0], "endpoint margins")
        print("left", *left, "right", *right, "width", right[0]-left[0])


if __name__ == "__main__":
    if sys.argv[1] == "cells":
        cells()
    else:
        check(sys.argv[1] == "compare", "mode")
        verify()
