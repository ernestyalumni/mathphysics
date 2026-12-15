"""L3a. Compute the full electric Gram tensors in signed rational coordinates."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"floors"))
from cubeio import Cube, D, labels, check, faceword


def key(s):
    return "".join("".join(map(str, p)) for p in sorted(
        sorted(s[j:j+2]) for j in range(0, 6, 2)))


def states():
    return (s for s in product(range(3), repeat=6) if sum(s) <= 6)


class Basis:
    def __init__(self, cube):
        # Parity flips identify the face independent of move directions.
        chart = {faceword(j): j for j in range(6)}
        self.moves = []
        for i, arcs in enumerate(cube.moves):
            local = [[] for _ in range(6)]
            for j, p in arcs:
                f = chart[(cube.w[i] ^ cube.w[j]) & 0x111111111111]
                local[f].append((j, p))
            self.moves.append(local)
        check(cube.w[0] == 0, "vacuum")
        self.cache = {(0,)*6: {0: 1}}

    def times(self, v, f):
        out = defaultdict(int)
        for i, a in v.items():
            for j, x in self.moves[i][f]:
                out[j] += a*x
        return {i: x for i, x in out.items() if x}

    def vector(self, s, backwards):
        if s in self.cache:
            return self.cache[s]
        f = next(i for i in (range(5, -1, -1) if backwards else range(6)) if s[i])
        y = list(s)
        y[f] -= 1
        v = self.times(self.vector(tuple(y), backwards), f)
        if s[f] == 2:
            y[f] -= 1
            for j, value in self.vector(tuple(y), backwards).items():
                v[j] = v.get(j, 0)-D**2*value
            v = {i: a for i, a in v.items() if a}
        self.cache[s] = v
        return v

    def vectors(self):
        forward = {s: self.vector(s, False) for s in states()}
        self.cache = {(0,)*6: {0: 1}}
        sums = defaultdict(lambda: defaultdict(int))
        for s in states():
            x = forward[s]
            check(x == self.vector(s, True), ("commutation", s))
            for i, a in x.items():
                sums[key(s)][i] += a
        print("order checks", len(forward), "keys", len(sums), file=sys.stderr)
        return sums


def build(path):
    cube = Cube(path)
    vectors = Basis(cube).vectors()
    signature = ["".join(map(str, sorted(labels(w)))) for w in cube.w]
    scale = {k: D**sum(map(int, k)) for k in vectors}
    for k, v in sorted(vectors.items()):
        for l, w in sorted(vectors.items()):
            if k > l:
                continue
            bins = defaultdict(F)
            for i in v.keys() & w.keys():
                bins[signature[i]] += cube.R[i]*(v[i]*w[i])
            for u, value in sorted(bins.items()):
                if value:
                    q = value/(scale[k]*scale[l])
                    print(k, l, u, q.numerator, q.denominator)


if __name__ == "__main__":
    build(sys.argv[1])
