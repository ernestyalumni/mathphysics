"""L1a. Deterministic Wilson power inputs and cube group checks."""
from array import array
from fractions import Fraction as F
from hashlib import sha256
from itertools import accumulate
from math import factorial, isqrt
from pathlib import Path
from struct import pack
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"floors"))
from cubeio import Cube, D, check, labels
from orbit import edge_actions

Q = 1 << 60
K = 80
BETAS = tuple(map(F, ("0.5", "1", "1.5", "2", "2.25", "2.3898", "2.5", "2.75", "3", "4")))


def poisson(beta):
    t = 6*beta
    mass = [F(1)]
    for k in range(1, 202):
        mass.append(mass[-1]*t/k)
    lower = sum(mass[:201])
    upper = lower+mass[201]/(1-t/202)
    grid = [Q*x//upper for x in mass[:K+1]]
    check(all(0 <= w <= Q*x/upper and Q*x/lower < w+2
              for x, w in zip(mass, grid)) and sum(grid) <= Q, "Poisson enclosure")
    check(Q*mass[K+1]/lower/(1-t/(K+2)) <= 8, "Poisson tail")
    return grid


def symmetries(cube):
    ix = {w: i for i, w in enumerate(cube.w)}
    actions = edge_actions()
    generators = [actions[h] for h in (1, 2, 4, 8, 16)]
    group = {tuple(range(12))}
    while True:
        expand = {tuple(g[e] for e in h) for g in generators for h in group}
        if expand <= group:
            break
        group.update(expand)
    check(group == set(actions) and len(group) == 48, "cube symmetry generators")

    def act(w, g):
        return ix[sum(x << (4*j) for x, j in zip(labels(w), g))]

    raw = [dict(col) for col in cube.moves]
    check(all(len(x) == len(y) and len(x) <= 96 for x, y in zip(raw, cube.moves)),
          "simple sparse matrix")
    perms = []
    for g in generators:
        p = [act(w, g) for w in cube.w]
        check(sorted(p) == list(range(cube.n)), "vertex action")
        for i, col in enumerate(raw):
            check(cube.R[p[i]] == cube.R[i] and cube.K[p[i]] == cube.K[i], "metric action")
            check({p[j]: x for j, x in col.items()} == raw[p[i]], ("signed matrix", i, g))
        perms.append(p)
    groups = []
    seen = set()
    for i, w in enumerate(cube.w):
        if i in seen:
            continue
        ids = sorted({act(w, g) for g in actions})
        check(ids[0] == i and not seen.intersection(ids) and 48 % len(ids) == 0, "group")
        check(all(cube.degree[j] == cube.degree[i] for j in ids), "degree preservation")
        groups.append(ids)
        seen.update(ids)
    check(len(seen) == cube.n, "all labels")
    return raw, perms, groups


def matrix(cube, raw):
    ptr, idx, val = [0], [], []
    denom = (12*D)**2
    for i, col in enumerate(raw):
        for j, x in sorted(col.items()):
            y = raw[j][i]
            check(x*y > 0 and cube.R[j]*x == cube.R[i]*y, "signed adjoint")
            t = x*y*Q*Q
            h = isqrt(t//denom)
            check(h*h*denom <= t < (h+1)**2*denom and 0 < h <= Q, "root enclosure")
            idx.append(j)
            val.append(h if x > 0 else -h)
        ptr.append(len(idx))
    # col is an outgoing column in the rational coordinates. It is also
    # the desired incoming row after the symmetric change of metric.
    return ptr, idx, val


def write_array(out, name, seq):
    word = array(name, seq)
    check(word.itemsize == (4 if name == "I" else 8), "word size")
    if sys.byteorder != "little":
        word.byteswap()
    word.tofile(out)


def build(path):
    cube = Cube(path)
    tab, perms, groups = symmetries(cube)
    ptr, src, coeff = matrix(cube, tab)
    rows = [i for i in range(cube.n) if cube.degree[i] <= 20]
    reps = [v[0] for v in groups if cube.degree[v[0]] <= 20]
    far = [v for v in groups if cube.degree[v[0]] > 20]
    starts = [0, *accumulate(map(len, far))]
    boundary = [i for v in far for i in v]
    sizes = cube.n, len(coeff), len(reps), len(rows), len(far), len(boundary), K, len(BETAS)
    check(len(rows) == 8168 and len(coeff) == 687912, "low and high sizes")
    weights = [w for b in BETAS for w in poisson(b)]
    with open("input.bin", "wb") as out:
        out.write(pack("<8I", *sizes))
        for sym, data in zip("IIqIIIIq", (ptr, src, coeff, reps, rows, starts, boundary, weights)):
            write_array(out, sym, data)
    with open("orbits.txt", "w") as out:
        for v in groups:
            print(cube.degree[v[0]], len(v), *v, file=out)
    with open("perms.bin", "wb") as out:
        for p in perms:
            write_array(out, "I", p)
    print("sizes", *sizes)
    print("signed generator edge comparisons", len(perms)*len(coeff))
    print("individual output size", 32*(K+1)+8*len(rows)*len(BETAS))
    print("input digest", sha256(Path("input.bin").read_bytes()).hexdigest())


if __name__ == "__main__":
    build(sys.argv[1])
