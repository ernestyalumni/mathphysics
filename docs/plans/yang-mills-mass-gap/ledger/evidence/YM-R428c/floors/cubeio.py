"""Shared access to the K5c1 integer graph. All indices use its frozen order."""
from fractions import Fraction as F
from hashlib import sha256
from math import factorial, prod
from pathlib import Path
import struct

D = 420**4
DIGEST = "a1d10f32d92a52308ad704d968e4056334adce1b53091da56313dd1f47bd89d7"
TRIPLES = [
    [4*a + ((v >> ((a+1) % 3)) & 1) + 2*((v >> ((a+2) % 3)) & 1) for a in range(3)]
    for v in range(8)
]
SECTORS = {
    "A": (1, 1, 1, 1, 1, 1),
    "E": (1, 1, -1, -1, 0, 0),
    "T": (1, -1, 0, 0, 0, 0),
}


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def faceword(f):
    return sum(1 << (4*e) for e in
               {t[b] for v, t in enumerate(TRIPLES) if (v >> (f//2)) & 1 == (f & 1)
                for b in range(3) if b != f//2})


def labels(w):
    return tuple((w >> (4*e)) & 15 for e in range(12))


def valid(l):
    for i, j, k in TRIPLES:
        t = l[i], l[j], l[k]
        if sum(t) % 2 or 2*max(t) > sum(t):
            return False
    return True


def metric(l):
    den = 1
    for i, j, k in TRIPLES:
        a, b, c = l[i], l[j], l[k]
        h = (a+b+c)//2
        den *= factorial(1+h)*factorial(h-a)*factorial(h-b)*factorial(h-c)
    return F(prod(k+1 for k in l), den)


class Cube:
    def __init__(self, path):
        binary = Path(path).read_bytes()
        check(sha256(binary).hexdigest() == DIGEST, "graph must be the verified K5c1 file")
        self.n, = struct.unpack_from("<Q", binary)
        self.w = struct.unpack_from("<%dQ" % self.n, binary, 8)
        self.faces = tuple(self.w.index(faceword(f)) for f in range(6))
        self.R, self.degree, self.K = [], [], []
        for word in self.w:
            l = labels(word)
            check(valid(l) and sum(l) % 2 == 0 and sum(l) <= 24, "labels")
            self.degree.append(sum(l))
            self.R.append(metric(l))
            self.K.append(sum(j*(j+2) for j in l)//2)
        self.moves = [[] for _ in self.w]
        for s, t, a, b in struct.iter_unpack("<IIiI", memoryview(binary)[8+8*self.n:]):
            check(D % b == 0, "integer row scaling")
            self.moves[s].append((t, a*(D//b)))
        check({i for i, k in enumerate(self.K) if k < 9} == {0, *self.faces}, "P space")
        check(all(self.R[i] == 1 for i in (0, *self.faces)), "normalized low labels")

    def mark(self, name):
        return {i: a for i, a in zip(self.faces, SECTORS[name]) if a}

    def orthogonal_matrix(self):
        """Return the normalized real S matrix, for witness discovery only."""
        import numpy as np
        from scipy.sparse import coo_matrix

        indices = [(s, t, x) for s, col in enumerate(self.moves) for t, x in col]
        s, t, value = np.array(indices, dtype=np.int64).T
        root = np.sqrt(np.array(self.R, dtype=float))
        val = value.astype(float)/D*(root[t]/root[s])
        S = coo_matrix((val, (t, s)), shape=(self.n, self.n)).tocsr()
        return root, (S+S.T)*0.5

    def scaled(self, vector):
        """Apply D S to a sparse integer column in the rational coordinates."""
        out = {}
        for i, x in vector.items():
            if x:
                for j, a in self.moves[i]:
                    out[j] = out.get(j, 0)+a*x
        return {j: x for j, x in out.items() if x}
