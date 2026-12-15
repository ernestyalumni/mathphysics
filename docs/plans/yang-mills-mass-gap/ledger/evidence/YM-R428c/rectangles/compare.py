"""L4b. L3d comparison with separate spatial and temporal arguments."""
from collections import defaultdict
from fractions import Fraction as F
from math import prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"pairtail"))
from orbits import W, coeff, ceil, project, check, orbits, read_squares

CASES = ((F(3), F(1, 2)), (F(7, 2), F(5, 2)), (F(4), F(3)),
         (F(4), F(7, 2)), (F(4), F(15, 4)), (F(4), F(4)))


def compare(reps, index, chart, data, t, beta):
    c = coeff(beta[1])[0]
    b = coeff(beta[0])[1]
    far = ceil(b[2]**6*b[3]**6, W**11)
    D = [ceil(prod(b[x] for x in j), W**11) for j in reps]
    tests = ((16, 4),)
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
    for t, beta in enumerate(CASES):
        compare(reps, index, chart, data, t, beta)


if __name__ == "__main__":
    main(*sys.argv[1:])
