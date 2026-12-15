"""L4c. Trial subspaces at the left argument and full-space ordered lower bounds."""
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
from math import isqrt
from pathlib import Path
import sys

SRC = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(SRC/"grid"), str(SRC/"surface")]
from restrict import GRID as BETA, OLD
import matrices
from matrices import H, check
from trials import trials, GRID


def paired(name):
    b = Path(name).read_bytes()
    check(b == Path("other-"+name).read_bytes(), "two reductions of "+name)
    return b.decode().splitlines()


def table(old):
    check(sha256(old.read_bytes()).hexdigest() ==
          "63ae05331b8f093e29e259abe8d1a9d43cd317d459977d6457ab0c638fbf2333", "prior intervals")
    rows = paired("matrices.txt")
    check(len(rows) == 27*561, "upper triangular records")
    data = defaultdict(dict)
    for line in rows:
        i, k, l, *e = line.split()
        q = data[int(i)]
        x = tuple(map(int, e))
        check(len(x) == 4 and k <= l and (k, l) not in q, "matrix key")
        check(x[0] <= x[1] and x[2] <= x[3], "interval order")
        q[k, l] = q[l, k] = x
    for line in old.read_text().splitlines():
        i, k, l, *e = line.split()
        check(data[BETA.index(OLD[int(i)])][k, l] == tuple(map(int, e)), "old matrix entry")
    keys = sorted({k for k, l in data[0]})
    check(keys[:2] == ["000000", "000001"] and len(keys) == 33 and len(data) == 27, "keys")
    return keys, data


def enclose(data, keys, pos, sign):
    form = []
    for i, k in enumerate(keys):
        lo, hi = zip(*(data[k, l][pos:pos+2] for l in keys))
        r = [x+y for x, y in zip(lo, hi)]
        r[i] += sign*(sum(hi)-sum(lo))
        form.append(r)
    return form


def project(data, vecs):
    def entry(v, w):
        return sum(a*sum(b*y for b, y in zip(w, row)) for a, row in zip(v, data))
    return [[entry(v, w) for w in vecs] for v in vecs]


def estimate(a, b, m, n):
    x, y, z = a[m][m], a[m][n], a[n][n]
    r, s, t = b[m][m], b[m][n], b[n][n]
    h = x*z-y*y
    d = r*t-s*s
    c = x*t+z*r-2*s*y
    check(min(r, t) > 0 and d >= 0, "compressed denominator")
    if d == 0:
        return 0, 0, 0
    disc = H**2*(c*c-4*h*d)
    root = isqrt(disc)
    larger = (H*c+root)//(2*d)
    smaller = (H*c-root-int(root**2 != disc))//(2*d)
    check(larger >= smaller, "ordered")
    return d, max(0, larger), max(0, smaller)


def evaluate(old):
    keys, data = table(old)
    v0 = {}
    prior = SRC/"surface"/"vectors.txt"
    check(sha256(prior.read_bytes()).hexdigest() ==
          "15221ee42e22c22f98ab0ec296066998057cb75de426ac145fde629e461c239c", "old vectors")
    for line in prior.read_text().splitlines():
        t, h, phase, *items = map(int, line.split())
        if h == 6:
            v0[BETA.index(OLD[t]), phase] = items
    check(len(v0) == 50, "old trials")
    with open("vectors.txt", "x") as out:
        for i in range(len(BETA)):
            vecs = [v for _, v, _ in trials(keys, data[i], 6)]
            vecs.append([0, GRID]+[0]*31)
            check(len(vecs) == 6, "basis")
            for phase, vec in enumerate(vecs):
                if (i, phase) in v0:
                    check(v0[i, phase] == vec, "old trial")
                print(i, phase, *vec, file=out)
            B = project(enclose(data[i], keys, 2, 1), vecs)
            for j in range(i, min(i+2, len(BETA))):
                A = project(enclose(data[j], keys, 0, -1), vecs)
                r = max(0, H*A[4][4]//B[4][4])
                for m, n in combinations(range(6), 2):
                    print(i, j, m, n, *estimate(A, B, m, n), r)


def report():
    values = [list(map(int, line.split())) for line in paired("values.txt")]
    check(len(values) == 795, "pair count")
    for i in range(len(BETA)):
        for j in range(i, min(i+2, len(BETA))):
            rows = [r for r in values if r[0:2] == [i, j]]
            check([(x[2], x[3]) for x in rows] == list(combinations(range(6), 2)), "pairs")
            count = sum(r[4] > 0 for r in rows)
            check(count and len({r[7] for r in rows}) == 1, "rank and reference")
            u = max(rows, key=lambda r: r[5])
            w = max(rows, key=lambda r: r[6])
            ref = next(r for r in rows if r[2:4] == [0, 5])
            check(u[5] >= w[6] >= 0 and u[5] >= u[7], "bounds")
            print(i, j, count, *u[2:4], u[5], *w[2:4], w[6], *ref[5:7], u[7])
            if i == 26:
                print("beta four", u[5] > 47*10**38, w[6] >= 2*ref[6], file=sys.stderr)
    print("all positive second", all(any(r[6] > 0 for r in values[p:p+15])
                                     for p in range(0, 795, 15)), file=sys.stderr)


if __name__ == "__main__":
    if sys.argv[1] == "matrix":
        matrices.BETAS = BETA
        matrices.build(SRC/"facegram"/"primary.txt")
    elif sys.argv[1] == "trials":
        evaluate(Path(sys.argv[2]))
    else:
        check(sys.argv[1] == "compare", "usage")
        report()
