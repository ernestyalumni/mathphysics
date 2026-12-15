"""L3d. Positive upper matrix on the orbits of complete cube words."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial as fact, prod, isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"recoupling"))
from characters import population, project, check

W = 10**30
BETAS = (F(11949, 5000), F(3), F(4))
TESTS = ((12, 4), (14, 4), (16, 4), (18, 4), (20, 4), (20, 5))


def ceil(a, b):
    return -((-a)//b)


def rad(p, q):
    a = p*W**2
    r = isqrt(a//q)
    return r+(r*r*q < a)


def coeff(beta):
    def series(z, i):
        terms = [(z/2)**(2*m+i)/(fact(m)*fact(m+i+1)) for m in range(82)]
        lo = sum(terms[:-1])
        return lo, lo+2*terms[-1]
    check(0 < beta <= 4 and 2*36 < 82*83, "series")
    c = sum((3*beta)**i/fact(i) for i in range(161))
    base = series(beta, 0)[0]
    b = [W]+[(W*series(beta, i)[1]/base).__ceil__() for i in range(1, 8)]
    a = [(W*(s+1)*series(3*beta, s)[1]/c).__ceil__() for s in range(15)]
    return a, b


def maps():
    # The permutation lists old edge positions in the new order.
    def edge(v, a):
        return 4*a+v[(a+1) % 3]+2*v[(a+2) % 3]
    out = []
    for axes, bits in product(permutations(range(3)), product(range(2), repeat=3)):
        p = [None]*12
        for v in product(range(2), repeat=3):
            u = tuple(v[axes[d]] ^ bits[d] for d in range(3))
            for d in range(3):
                j, i = edge(u, d), edge(v, axes[d])
                check(p[j] in (None, i), "permutation")
                p[j] = i
        check(sorted(p) == list(range(12)), "cube permutation")
        out.append(tuple(p))
    check(len(set(out)) == 48, "cube group")
    return out


def planar():
    # All images of the first face under its stabilizer.
    out = set()
    for p in maps():
        r, x = project(p)
        if set(r) == set(range(4)) and set(x) == {4, 5, 8, 10}:
            out.add((r, tuple((4, 5, 8, 10).index(e) for e in x)))
    check(len(out) == 8, "planar group")
    return out


def read_squares(path):
    data = defaultdict(list)
    with open(path) as f:
        for row in f:
            r, x, y, s, p, q = row.split()
            pos = tuple(tuple(map(int, a)) for a in (r, x, y))
            data[pos].append((int(s), rad(int(p), int(q))))
    for (r, x, y), entries in list(data.items()):
        data[r, y, x] = entries
    for pr, px in planar():
        def apply(v, perm=px):
            return tuple(v[h] for h in perm)
        for (r, x, y), entries in data.items():
            check(data.get((apply(r, pr), apply(x), apply(y))) == entries, "planar squares")
    return data


def orbits(path):
    words = population(path)
    g = maps()
    reps, index = [], {}
    for j in words:
        if j in index:
            continue
        orbit = {tuple(j[u] for u in p) for p in g}
        check(48 % len(orbit) == 0 and all(x not in index for x in orbit), "orbits")
        index.update((x, len(reps)) for x in orbit)
        reps.append(j)
    check(len(index) == len(words) and all(j in index for j in words), "partition")
    chart = [defaultdict(list) for _ in range(3)]
    for j, i in index.items():
        if sum(j) <= 12:
            continue
        for a in range(3):
            r, x = project(j, a)
            chart[a][r].append((i, x, project(j, a, 1)[1]))
    return reps, index, chart


def compare(reps, index, chart, data, t, beta):
    c, b = coeff(beta)
    far = ceil(b[2]**6*b[3]**6, W**11)
    D = [ceil(prod(b[x] for x in j), W**11) for j in reps]
    tests = TESTS if t == 2 else ((20, 4),)
    def kept(i, d, cap):
        return sum(reps[i]) > d or max(reps[i]) > cap
    active = {i for i in range(len(reps)) if kept(i, *tests[0])}
    # Fully populate from the rectangular paired faces, with holes left at zero.
    factor = defaultdict(dict)
    for (r, x, y), entries in data.items():
        v = ceil(sum(c[s]*u for s, u in entries), W)
        if v:
            factor[r, x][y] = v
    matr = {}
    for i in sorted(active):
        u = reps[i]
        col = defaultdict(int)
        for a in range(3):
            r, x = project(u, a)
            y = project(u, a, 1)[1]
            A, B = factor[r, x], factor[r, y]
            for j, x1, y1 in chart[a][r]:
                if j in active and x1 in A and y1 in B:
                    col[j] += A[x1]*B[y1]
        check(col[i] > 0, "positive diagonal")
        matr[i] = col
    sizes = [0]*len(reps)
    for i in index.values():
        sizes[i] += 1
    for i, row in matr.items():
        for j, x in row.items():
            check(sizes[i]*x == sizes[j]*matr[j].get(i, 0), "orbit balance")
    print("case", t, "rows", len(matr), "entries", sum(map(len, matr.values())), file=sys.stderr)
    for d, cap in tests:
        allowed = {i for i in active if kept(i, d, cap)}
        n = sum(sizes[i] for i in allowed)
        largest = max(D[i] for i in allowed)
        v = {i: 1 for i in allowed}
        for k in range(5):
            z = {i: x*D[i] for i, x in v.items()}
            y = {i: sum(a*z[j] for j, a in matr[i].items() if j in allowed) for i in allowed}
            bound = max(ceil(q, 3*W**2*v[i]) for i, q in y.items())
            print(t, d, cap, k, n, largest, bound, far, bound+far)
            top = max(y.values())
            check(top > 0, "quotients")
            v = {i: 1+W*q//top for i, q in y.items()}


def main(words, squares):
    reps, index, chart = orbits(words)
    data = read_squares(squares)
    for t, beta in enumerate(BETAS):
        compare(reps, index, chart, data, t, beta)


if __name__ == "__main__":
    main(*sys.argv[1:])
