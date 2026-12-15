"""K5c6c. Quantify two controls below the originally reported precision."""
from fractions import Fraction as F
from math import isqrt, lcm
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"snapshots"))
from prepare import Cube, C, D, CUTS, U, check, labels, pin

DIGITS = (18, 24, 30, 36, 42, 48, 60)
W = 10**60


def quadratic(X, Y, Z, g, h, j, L):
    # det(A-tB)=a t^2-b t+c using symmetric 2 by 2 entries.
    a = g*j-h*h
    b = X*j+Z*g-2*Y*h
    c = X*Z-Y*Y
    disc = (b*b-4*a*c)*L*L
    check(a > 0 and disc >= 0, "pencil")
    s = isqrt(disc)
    r = s+int(s*s < disc)
    return ((L*b-r)//(2*a), -((-L*b+s)//(2*a)),
            (L*b+s)//(2*a), -((-L*b-r)//(2*a)))


def scalar(path):
    from hashlib import sha256
    check(sha256(Path(path).read_bytes()).hexdigest()+"  independent.txt" in
          (ROOT/"snapshots/results.sha256").read_text().splitlines(), "forms")
    H, B = [], []
    for line in Path(path).read_text().splitlines():
        d, J, i, j, g, k, s = map(int, line.split())
        if (d, J) == (20, 5) and 76 <= i <= j <= 77:
            H.append(k*D-s)
            B.append(g*D)
    x, y, z = H
    check(y != 0 and x*z > x*z-y*y, "determinant mutation")
    for n in DIGITS:
        print(n, *quadratic(*H, *B, 10**n), *quadratic(x, 0, z, *B, 10**n))


def run(graph, inputs):
    pin(inputs)
    ix = {w: i for i, w in enumerate(graph.w)}
    def rotated(w):
        return ix[((w & ((1 << 32)-1)) << 16) | (w >> 32)]
    shift = [rotated(w) for w in graph.w]
    link = [max(labels(w)) for w in graph.w]
    den = lcm(*(r.denominator for r in graph.R))
    weight = [int(r*den) for r in graph.R]
    def dot(x, y):
        return sum(weight[i]*v*y.get(i, 0) for i, v in x.items())
    def quotient(x, a, b):
        K = sum(weight[i]*v*v*graph.K[i] for i, v in x.items())
        s = dot(x, graph.scaled(x))
        return F(2*b*D*K-a*s, 2*b*D*dot(x, x))
    with open(inputs) as f:
        for d in CUTS:
            q = [i for i in range(graph.n) if graph.degree[i] <= d and graph.K[i] >= 9]
            for c in C:
                g, angle, row, triplet = (next(f) for _ in range(4))
                a, b, degree, tag, t, gamma, scale, n, *tail = row.split()
                a, b = int(a), int(b)
                check((d, c, "E", len(q), len(tail)) ==
                      (int(degree), F(a, b), tag, int(n), int(n)), "input row")
                orig = {i: -int(x) for i, x in zip(q, tail)}
                # All six face keys belong to the cyclic orbit, including two zeros.
                orig.update({i: 0 for i in graph.faces})
                orig.update({i: v*U for i, v in graph.mark("E").items()})
                for J in range(1, 6):
                    x = {i: v for i, v in orig.items() if link[i] <= J}
                    bad = {i: v+x[shift[i]]+x[shift[shift[i]]] for i, v in x.items()}
                    good = {i: 3*v-bad[i] for i, v in x.items()}
                    check(dot(bad, good) == 0, "cyclic components")
                    m = F(dot(bad, bad), 9*dot(x, x))
                    old, new = quotient(x, a, b), quotient(good, a, b)
                    error = abs(old-new)
                    print(d, a, b, J, (W*old).__floor__(), (W*new).__floor__(),
                          (W*m).__floor__(), (W*error).__ceil__(), int(not error),
                          int(error <= 120*m), int(error*10**23 < 1))


def compare():
    first = Path("primary.txt").read_text().splitlines()
    peer = Path("independent.txt").read_text().splitlines()
    check(first == peer and len(first) == 292, "resolution match")
    print("matched", len(first))
    for row in first[:7]:
        n, *values = map(int, row.split())
        print(n, "scalar detected", values[:4] != values[4:])
        if n == 18:
            check(values[:4] == values[4:], "earlier grid")
        if n == 60:
            for j in (0, 2):
                print("mutated minus correct in 1e-60 units", values[j+4]-values[j+1],
                      values[j+5]-values[j])
    table = [list(map(int, row.split())) for row in first[7:]]
    check(all(row[9] for row in table), "Rayleigh bound")
    print("corr nonzero", sum(row[6] > 0 for row in table))
    print("changed quotient", sum(1-row[8] for row in table))
    print("fail count 1e-23", sum(1-row[10] for row in table))
    for i, label in ((6, "weight floor"), (7, "energy change ceiling")):
        row = max(table, key=lambda x: x[i])
        print("maximum", label, row[i], "at", *row[:4])


if __name__ == "__main__":
    if sys.argv[1] == "compare":
        compare()
    else:
        scalar(sys.argv[3])
        run(Cube(sys.argv[1]), sys.argv[2])
