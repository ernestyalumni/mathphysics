"""Enumerate every candidate leading SU(2) character surface at the source."""
from collections import Counter, defaultdict
from functools import lru_cache
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import sys

ORIGIN = (0, 0, 0, 0)


def lattice(L):
    @lru_cache(None)
    def shift(x, i, step):
        y = list(x)
        y[i] = (x[i] + step) % L
        return tuple(y)

    @lru_cache(None)
    def boundary(face):
        x, i, j = face
        return ((x, i), (shift(x, i, 1), j), (shift(x, j, 1), i), (x, j))

    @lru_cache(None)
    def incident(edge):
        x, i = edge
        return tuple((y, min(i,j), max(i,j)) for j in range(4) if j != i
                     for y in (x,shift(x,j,-1)))

    def closed_sets(anchor):
        seen = set()
        closed = set()
        def search(faces):
            if faces in seen:
                return
            seen.add(faces)
            edges = Counter(edge for p in faces for edge in boundary(p))
            free = [edge for edge, count in edges.items() if count == 1]
            if not free:
                closed.add(faces)
                return
            if len(faces) == 6:
                return
            for p in incident(min(free)):
                if p not in faces:
                    search(faces | {p})
        search(frozenset([anchor]))
        return closed

    def cube(x, axes):
        faces = []
        for pos, normal in enumerate(axes):
            tangents = [i for i in axes if i != normal]
            sign = (-1)**pos
            faces.append(((x,*tangents),-sign))
            faces.append(((shift(x,normal,1),*tangents),sign))
        return faces

    source = {}
    for j in range(1,4):
        source[ORIGIN,0,j] = 1
        source[shift(ORIGIN,j,-1),0,j] = -1
    expected = {}
    for j,k in combinations(range(1,4),2):
        for dj in (0,-1):
            for dk in (0,-1):
                x = shift(shift(ORIGIN,j,dj),k,dk)
                oriented = cube(x,(0,j,k))
                expected[frozenset(p for p,_ in oriented)] = oriented
    anchored = closed_sets((ORIGIN,0,1))
    assert len(anchored) == 4
    assert all(s in expected for s in anchored)
    # All six marked faces are translates and axis permutations of the anchor.
    # Each of the twelve expected cubes contains at least one marked face.
    assert len(expected) == 12 and all(s.intersection(source) for s in expected)
    weights = Counter()
    patterns = []
    for oriented in expected.values():
        by_vertex = defaultdict(int)
        a = []
        for face,sign in oriented:
            weight = source.get(face,0)
            a.append(weight)
            by_vertex[face[0]] += sign * weight
        assert sum(by_vertex.values()) == 0
        weights[sum(n*n for n in by_vertex.values())] += 1
        patterns.append(tuple(a))
    return weights, patterns


if __name__ == '__main__':
    for side in range(3, 16):
        weights, patterns = lattice(side)
        assert weights == {0:3, 2:9}
        print(f'L={side}: four closed supports through marked face, twelve sourced cubes; vertex square histogram {sorted(weights.items())}')
    expected = -sum(w*n for w,n in weights.items()) * Fraction(1,1024)
    print(f'coefficient of beta^6 in d_t^2 log Z: {expected}')
    if len(sys.argv) > 1:
        # Only parses the independent product-Haar tensor sums.
        vals = {int(a):Fraction(int(b),4**12)
                for a,b in (line.split() for line in Path(sys.argv[1]).read_text().splitlines())}
        assert vals[0] == Fraction(1,1024)
        checked = 0
        for a in patterns:
            checked -= sum(x*x for x in a) * vals[0]
            for i,j in combinations(range(6),2):
                checked += 2 * a[i]*a[j]*vals[(1<<i)|(1<<j)]
        assert checked == expected
        print(f'independent two-color tensor integration: {checked}')
