"""L4d. Adapted from L2c. Integer sufficient statistics for finite Wilson matrices and exterior costs."""
from fractions import Fraction as F
from hashlib import sha256
from math import factorial, isqrt, prod
from pathlib import Path
from struct import unpack, unpack_from
import sys

SOURCES = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SOURCES/"isostep"))
sys.path.insert(0, str(SOURCES/"grid"))
from prepare import Q, K
from restrict import GRID as BETAS
from cubeio import DIGEST, check, labels, faceword

H = 10**30
B = H**3
C = Q*H**2
NCOL = 89
NLOW = 1922
STRIDE = (K+2)*32+8*NLOW*len(BETAS)


def word_scale(beta):
    def sums(n):
        # Positive I_n(beta) series, next-term ratio below 1/2 on the grid.
        t = beta/2
        q = sum(t**(n+2*k)/(factorial(k)*factorial(n+k)) for k in range(65))
        return q, q+2*t**(n+130)/(factorial(65)*factorial(n+65))
    p = [sums(j) for j in range(1, 8)]
    lo = [B]+[(B*x/p[0][1]).__floor__() for x, _ in p[1:]]
    hi = [B]+[(B*x/p[0][0]).__ceil__() for _, x in p[1:]]
    check(all(0 < a <= b <= B for a, b in zip(lo, hi)), "link multiplier")
    def weight(vec):
        base = B**len(vec)
        a = H**2*prod(lo[k] for k in vec)
        b = H**2*prod(hi[k] for k in vec)
        value = isqrt(a//base)
        check(value*value*base <= a <= b <= (value+2)**2*base, "edge interval")
        return value
    return weight


def read_graph(graph, folder, src):
    data = Path(graph).read_bytes()
    check(sha256(data).hexdigest() == DIGEST, "graph digest")
    n, = unpack_from("<Q", data)
    words = unpack_from("<%dQ" % n, data, 8)
    rows = [i for i, w in enumerate(words) if sum(labels(w)) <= 16]
    pos = {x: j for j, x in enumerate(rows)}
    low, high, group = [], [], []
    for line in (folder/"orbits.txt").read_text().splitlines():
        d, size, *ix = map(int, line.split())
        l = tuple(sorted(labels(words[ix[0]])))
        check(len(ix) == size and d == sum(l)
              and all(tuple(sorted(labels(words[j]))) == l for j in ix), "orbit")
        if d > 16:
            high.append(l)
        else:
            low.append(l)
            group.append([pos[j] for j in ix])
    high.append((2,)*10+(3,)*2)
    check(len(rows) == NLOW and len(group) == NCOL, "dimension")
    check(src.stat().st_size == STRIDE*NCOL, "column sizes")
    for path, base, label in ((src, "grid", src.name),
                              (folder/"orbits.txt", "isostep", "orbits.txt")):
        verify = (SOURCES/base/"results.sha256").read_text().splitlines()
        digest = sha256()
        with path.open("rb") as reader:
            while blob := reader.read(1 << 20):
                digest.update(blob)
        check(digest.hexdigest()+"  "+label in verify, "raw digest")
    empty = [j for j, l in enumerate(low) if not sum(l)]
    faces = [j for j, l in enumerate(low) if sum(l) == 4]
    check(len(empty) == len(faces) == 1 and len(group[faces[0]]) == 6, "low seeds")
    v, f = empty[0], faces[0]
    marks = [words[rows[i]] for i in group[f]]
    check(set(marks) == {faceword(i) for i in range(6)}, "face assignments")
    opp = next(j for j, w in enumerate(marks) if not (w & marks[0]))
    return group, low, high, v, f, opp


def shells(src):
    with src.open("rb") as raw:
        for j in range(NCOL):
            raw.seek(STRIDE*j)
            check(raw.read(32) == bytes(32), "step zero")
            data = raw.read(32*(K+1))
            yield tuple(int.from_bytes(data[k:k+16], "little")
                        for k in range(0, len(data), 16))


def forms(src, t, g, v, f, opp):
    # Store unweighted orbit sums as column lists and weight afterwards.
    linear, square = [], []
    coords = {}
    with src.open("rb") as raw:
        for j in range(NCOL):
            raw.seek(j*STRIDE+32*(K+2)+8*t*NLOW)
            z = unpack("<%dq" % NLOW, raw.read(8*NLOW))
            if j in (v, f):
                coords[j] = (z[g[v][0]], tuple(z[p] for p in g[f]))
            u, w = [], []
            for row in g:
                x = [z[i] for i in row]
                u.append(sum(x))
                w.append(sum(a*a for a in x))
            linear.append(u)
            square.append(w)
    a, fv = coords[v]
    q, fs = coords[f]
    adj = [x for i, x in enumerate(fs) if i not in (0, opp)]
    check(len(set(adj)) == len(set(fv)) == 1, "six mark symmetry")
    return linear, square, (a, fv[0], q, fs[0], fs[opp], adj[0])


def process(graph, original, src):
    src = Path(src)
    folder = Path(original)
    g, low, high, v, f, opp = read_graph(graph, folder, src)
    size = list(map(len, g))
    shell = list(shells(src))
    for t, beta in enumerate(BETAS):
        multiplier = word_scale(beta)
        b = list(map(multiplier, low))
        exterior = max(map(multiplier, high))
        b2 = [a*a for a in b]
        scale2 = [x*k for x, k in zip(size, b2)]
        for s in range(min(t+2, len(BETAS))):
            raw, sq, seed = forms(src, s, g, v, f, opp)
            seed = [x*y*z for x, y, z in zip(seed, [b[v], b[f], b[v], b[f], b[f], b[f]],
                                            [b[v], b[v], b[f], b[f], b[f], b[f]])]
            weight = [[z*b[j]*b[i] for i, z in enumerate(col)] for j, col in enumerate(raw)]
            norm = [[z*scale2[j]*b2[i] for i, z in enumerate(col)] for j, col in enumerate(sq)]
            for d in (16,):
                for cap in (4,):
                    keep = [j for j, l in enumerate(low) if sum(l) <= d and l[-1] <= cap]
                    reject = set(range(NCOL)).difference(keep)
                    y = (max([exterior]+[b[j] for j in reject])+2)**2
                    rank = sum(size[j] for j in keep)
                    bsum = sum(scale2[j] for j in keep)
                    frob = sum(sum(norm[j][i] for i in keep) for j in keep)
                    u = [int(j == v) for j in range(NCOL)]
                    ray = []
                    for step in range(5):
                        z = [0]*NCOL
                        for j in keep:
                            col = weight[j]
                            z[j] = sum(col[i]*u[i] for i in keep)
                        bot = sum(size[j]*u[j]**2 for j in keep)
                        top = sum(size[j]*u[j]*z[j] for j in keep)
                        check(bot > 0, "power vector")
                        ray.append(H*top//(C*bot))
                        u = z
                    control = [sum(scale2[j]*shell[j][k] for j in keep)
                               for k in range(2*(K+1))]
                    print(t, s, d, cap, rank, bsum, y, frob, *ray, *seed,
                          *control[::2], *control[1::2])
        sys.stdout.flush()


if __name__ == "__main__":
    process(*sys.argv[1:])
