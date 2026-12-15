"""K5c7a. Unprojected residual images and independent snapshot reconstruction."""
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"snapshots"))
sys.path.insert(0, str(ROOT/"continuation"))
from prepare import Cube, C, R0, D, U, Z, check, labels, pin
from primary import det

KNOTS = (F(1, 2), F(1), F(3, 2), F(7, 4))
TAGS = {"A": "GA", "E": "E", "T": "T"}
LENGTH = {"A": 6, "E": 4, "T": 2}
CAPS = (3, 4, 5)


def sources(cube, path):
    pin(path)
    ix = [i for i in range(cube.n) if cube.K[i] >= 9 and cube.degree[i] <= 20]
    loc = {word: i for i, word in enumerate(cube.w)}
    rotate = [loc[((word & ((1 << 32)-1)) << 16)+(word >> 32)] for word in cube.w]
    table = {}
    with open(path) as f:
        for row in f:
            a, b, d, tag, t, g, h, n, *tail = row.split()
            a, b, t = map(int, (a, b, t))
            c = F(a, b)
            if int(d) != 20 or c not in KNOTS:
                continue
            check(len(ix) == len(tail) == int(n), "index length")
            v = {j: -int(y) for j, y in zip(ix, tail)}
            if tag == "E":
                v = {j: 2*y-v[rotate[j]]-v[rotate[rotate[j]]] for j, y in v.items()}
            if tag in "GA":
                r = (-1 if tag == "G" else 1)
                decomp = (-r*3*a*Z*U, r*b*t*U, r*b*t)
            else:
                decomp = (0, U*(3 if tag == "E" else 1), 1)
            table[c, tag] = {j: y for j, y in v.items() if y}, decomp
    check(len(table) == 16, "selected sources")
    return table


def keys(block):
    return [(c, tag) for c in KNOTS for tag in TAGS[block]]


def measure(cube, path):
    data = sources(cube, path)
    weights = [int(R0*r) for r in cube.R]
    check(all(R0 % r.denominator == 0 for r in cube.R), "metric")
    cap = [max(labels(w)) for w in cube.w]
    category = [k if n > 20 else 0 for n, k in zip(cube.degree, cube.K)]
    buckets = sorted(set(category))
    check(43 <= buckets[1] <= buckets[-1] <= 96, "high shell")
    def act(v):
        return {j: y for j, y in cube.scaled(v).items() if cube.K[j] >= 9}
    reached = False
    for J in CAPS:
        for block in TAGS:
            u = [{j: a for j, a in data[key][0].items() if cap[j] <= J}
                 for key in keys(block)]
            m = len(u)
            images = [act(v) for v in u]
            reached |= any(cube.degree[j] == 24 for v in images for j in v)
            columns = [act(cube.mark(block)), *u,
                       *[{j: cube.K[j]*a for j, a in v.items()} for v in u], *images]
            h = defaultdict(int)
            for i, left in enumerate(columns):
                for k, value in left.items():
                    val = weights[k]*value
                    b = category[k]
                    check(not b or i >= 2*m+1, "unexpected high support")
                    for j in range(i, len(columns)):
                        a = columns[j].get(k)
                        if a:
                            h[b, i, j] += val*a
            for b in buckets:
                for i in range(2*m+1 if b else 0, 3*m+1):
                    for j in range(i, 3*m+1):
                        print(J, block, b, i, j, h[b, i, j])
    check(reached, "degree 24 required")


def verification(cube, expanded, forms):
    raw = Path("primary.txt").read_bytes()
    check(raw == Path("independent.txt").read_bytes(), "independent integer comparison")
    print("matched residual products", len(raw.splitlines()))
    tab = {}
    for line in raw.splitlines():
        j, block, b, i, k, value = line.split()
        key = int(j), block.decode(), int(b), int(i), int(k)
        check(key not in tab, "duplicate key")
        tab[key] = int(value)
    data = sources(cube, expanded)
    f = Path(forms)
    check(sha256(f.read_bytes()).hexdigest()+"  independent.txt" in
          (ROOT/"snapshots/results.sha256").read_text().splitlines(), "K5c6a input")
    snap = {}
    for line in f.read_text().splitlines():
        d, j, i, k, *vals = map(int, line.split())
        if d == 20 and j in CAPS:
            snap[j, i, k] = vals
    buckets = sorted({k for k, n in zip(cube.K, cube.degree) if n > 20})
    print("K buckets", *buckets)
    count = ncols = high = 0
    for J in CAPS:
        for block in TAGS:
            keep = keys(block)
            m, N = len(keep), LENGTH[block]
            def gram(i, j, b=0):
                return tab[J, block, b, min(i, j), max(i, j)]
            check(gram(0, 0) == (11 if block == "A" else 5)*N*D*D*R0, "Q source norm")
            for i, key in enumerate(keep, start=1):
                q = [[gram(a, b) for a in range(1, i+1)] for b in range(1, i+1)]
                check(det(q) > 0, ("Gram prefix", J, key))
                ncols += 1
                c, tag = key
                eid = 4*(1+C.index(c))+"GAET".index(tag)
                a, b, r = data[key][1]
                hh = 2*m+i
                check(sum(gram(hh, hh, k) for k in buckets) > 0, "high-shell mass")
                high += int(any(gram(hh, hh, k) > 0 for k in buckets))
                for j, other in enumerate(keep[i-1:], start=i):
                    c1, tag1 = other
                    oid = 4*(1+C.index(c1))+"GAET".index(tag1)
                    a1, b1, r1 = data[other][1]
                    check(gram(i, m+j) == gram(j, m+i) and
                          gram(i, 2*m+j) == gram(j, 2*m+i), "K and S symmetric")
                    ordinary = R0*(a*a1+N*b*b1)+r*r1*gram(i, j)
                    kinetic = 6*N*R0*b*b1+r*r1*gram(i, m+j)
                    magnetic = ((D*R0*6*(a*b1+a1*b) if block == "A" else 0)
                                +b*r1*gram(0, j)+b1*r*gram(0, i)+r*r1*gram(i, 2*m+j))
                    check([ordinary, kinetic, magnetic] == snap[J, eid, oid], "K5c6a overlap")
                    count += 1
    check(count == 168 and high == ncols == 48, "overlap or shell count")
    changes = sum(v != tab[4, s, k, i, j] for (a, s, k, i, j), v in tab.items() if a == 5 and k)
    check(changes, "upper cap change")
    print("positive prefix minors and nonzero shell squares", ncols)
    print("K5c6a triples rebuilt", count)
    print("high changes 4 to 5", changes)


if __name__ == "__main__":
    if sys.argv[1] == "make":
        measure(Cube(sys.argv[2]), sys.argv[3])
    else:
        check(sys.argv[1] == "verify", "mode")
        verification(Cube(sys.argv[2]), sys.argv[3], sys.argv[4])
