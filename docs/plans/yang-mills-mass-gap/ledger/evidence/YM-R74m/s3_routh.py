"""Independent finite S3 disk counts by Cayley transform and integer Routh arrays."""

from fractions import Fraction as F
from functools import lru_cache
from math import comb, gcd, lcm, prod
from pathlib import Path
from importlib.util import module_from_spec, spec_from_file_location

core_path = Path(__file__).resolve().parents[1] / "YM-R71" / "replica_check.py"
core_spec = spec_from_file_location("replica_core", core_path)
core = module_from_spec(core_spec)
core_spec.loader.exec_module(core)


def primitive(values):
    common = 0
    for x in values:
        common = gcd(common, x)
    return [x // common for x in values] if common else values


def as_int(poly):
    den = lcm(*(v.denominator for v in poly))
    values = [int(x * den) for x in poly]
    while len(values) > 1 and not values[-1]:
        values.pop()
    return primitive(values)


def shift(poly, center):
    return as_int([sum(F(poly[j] * comb(j, i)) * center**(j - i)
                       for j in range(i, len(poly))) for i in range(len(poly))])


class Degenerate(Exception):
    pass


def disk(poly, radius):
    """z=r(1-s)/(1+s) maps |z|<r to Re(s)>0. Use Routh first-column signs."""
    d = len(poly) - 1
    if not d:
        return 0
    u, v = radius.numerator, radius.denominator
    h = [0] * (d + 1)
    for k, coeff in enumerate(poly):
        a = coeff * u**k * v**(d - k)
        for i in range(k + 1):
            b = a * (-1)**i * comb(k, i)
            for j in range(d - k + 1):
                h[i + j] += b * comb(d - k, j)
    if not h[0] or not h[-1]:
        raise Degenerate("real root on circle")
    h.reverse()
    first, second = primitive(h[::2]), primitive(h[1::2])
    signs = []
    for _ in range(d):
        if not first[0] or not second[0]:
            raise Degenerate("zero Routh pivot")
        signs.append(first[0] > 0)
        if len(first) == 1:
            first, second = second, []
            break
        row = [(second[0] * first[i] - first[0] * (second[i] if i < len(second) else 0))
               * (1 if second[0] > 0 else -1) for i in range(1, len(first))]
        first, second = second, primitive(row)
    if not first or not first[0]:
        raise Degenerate("final zero pivot")
    signs.append(first[0] > 0)
    assert len(signs) == d + 1
    return sum(a != b for a, b in zip(signs, signs[1:]))


def bracket(poly):
    lo, hi = F(0), F(3)
    while not disk(poly, hi):
        hi *= 2
    while hi - lo > F(1, 10000):
        for p, q in ((1, 2), (1, 3), (2, 3)):
            mid = lo + (hi - lo) * p / q
            try:
                n = disk(poly, mid)
                break
            except Degenerate:
                continue
        else:
            raise RuntimeError("all probe radii degenerate")
        if n:
            hi = mid
        else:
            lo = mid
    assert disk(poly, lo) == 0 and disk(poly, hi) > 0
    return lo, hi, disk(poly, hi)


@lru_cache(None)
def slab(w, scalar):
    free = core.compose([core.base] * w)
    full = core.compose([core.bare] * w)
    n = core.ns
    mats = [[[F(0) for _ in range(n)] for _ in range(n)] for _ in range(4)]
    for i, source in enumerate(core.orbits):
        s = source[0]
        x = core.states[s]
        for j, target in enumerate(core.orbits):
            for t in target:
                y = core.states[t]
                d1, d2 = (F(5 if a == b else -1, 2**w) for a, b in zip(x, y))
                b = F(full[s][t], free[s][t]) / scalar**w - 1
                coeffs = (1, d1 + d2 + b, d1*d2 + d1*b + d2*b, d1*d2*b)
                for k, coeff in enumerate(coeffs):
                    mats[k][i][j] += F(coeff, len(core.states))
    den = lcm(*(x.denominator for mat in mats for row in mat for x in row))
    return den, [[[int(x * den) for x in row] for row in mat] for mat in mats]


def partition(ws, scalar):
    poly, den = [core.eye(core.ns)], 1
    for w in ws:
        scale, local = slab(w, scalar)
        nxt = [None] * (len(poly) + 3)
        for k, p in enumerate(poly):
            for j, matrix in enumerate(local):
                term = core.mm(p, matrix)
                nxt[k + j] = term if nxt[k + j] is None else core.add(nxt[k + j], term)
        poly = nxt
        den *= scale
    return [F(core.tr(mat), den) for mat in poly]


def main():
    # Real roots 1,-2,3 and a pure imaginary conjugate pair.
    cubic = [6, -5, -2, 1]
    assert [disk(cubic, F(x, 2)) for x in (1, 3, 5, 7)] == [0, 1, 2, 3]
    assert [disk([1, 0, 4], F(x, 10)) for x in (4, 6)] == [0, 2]
    schedules = [(2, 3, 2, 3, 2), (2, 2, 2, 2, 2, 2), (3, 3, 3, 3)]
    physical = None
    print("widths\tc\tgeometry\tdegree\tN_unit\tN_2\tzero_radius_lo\tzero_radius_hi\tmultiplicity\tN_half_33/64\tN_half_3/4\tcenter_radius_lo\tcenter_radius_hi", flush=True)
    for ws in schedules:
        for scalar in (F(1), F(3, 2)):
            zs, zd = (partition(w, scalar) for w in (ws, ws * 2))
            key = (sum(zs) * scalar**sum(ws), sum(zd) * scalar**(2*sum(ws)))
            if physical is None:
                physical = key
            assert key == physical
            assert zs[0] == zd[0] == 1
            for label, p in (("short",zs),("double",zd)):
                poly = as_int(p)
                at_half = shift(poly, F(1, 2))
                low, high, k = bracket(poly)
                cl, ch, _ = bracket(at_half)
                if ws == schedules[0] and scalar == 1:
                    bounds = ((F(394562, 10**6), F(394564, 10**6), 1) if label=="short"
                              else (F(387388,10**6), F(387391,10**6), 2))
                    assert (disk(poly,bounds[0]),disk(poly,bounds[1])) == (0,bounds[2])
                print(",".join(map(str,ws)), scalar, label, len(poly)-1,
                      disk(poly,F(1)), disk(poly,F(2)), low, high, k,
                      disk(at_half,F(33,64)), disk(at_half,F(3,4)), cl, ch, sep="\t", flush=True)
    print("unscaled native one-period and two-period masses", *physical, sep="\t")
    print("common exact native purity", physical[1] / physical[0]**2, sep="\t")


if __name__ == "__main__":
    main()
