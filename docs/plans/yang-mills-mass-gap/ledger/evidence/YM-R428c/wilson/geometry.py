"""Periodic cubic geometry, shortest loops and the exact twisted determinants."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product


class Torus:
    def __init__(self, L):
        assert L in (2, 4)
        self.L = L
        sites = list(product(range(L), repeat=3))
        self.E = 3*L**3
        self.edges = [(v, a) for v in sites for a in range(3)]
        self.end = {}
        self.inc = {v: [] for v in sites}
        self.sign = {}
        for edge in self.edges:
            v, a = edge
            w = self.step(v, a)
            self.end[edge] = (v, w)
            self.inc[v].append((edge, w))
            self.inc[w].append((edge, v))
            self.sign[edge] = (1 << a) if w[a] == 0 else 0
        self.conflict = {e: set() for e in self.edges}
        self.squares = set()
        for v in sites:
            for a, b in combinations(range(3), 2):
                face = frozenset([(v, a), (v, b), (self.step(v, a), b), (self.step(v, b), a)])
                for e in face:
                    self.conflict[e].update(face-{e})
                self.squares.add(face)
        assert len(self.squares) == self.E
        assert max(map(len, self.conflict.values())) <= 12
        self.g = L
        self.cycles = self.walks(L)
        self.counts = Counter(map(self.flux, self.cycles))
        assert len(self.cycles) == (12 if L == 2 else 240)
        assert self.counts == Counter({0: 0 if L == 2 else 192, 1: L*L, 2: L*L, 4: L*L})
        arms = [(c, self.flux(c), self.independent(c)) for c in self.cycles]
        # Key = (capacities of each loop, capacity of the differing links).
        self.pairs = Counter()
        for c, f, i in arms:
            for d, h, j in arms:
                if f == h:
                    q = self.independent(c ^ d)
                    self.pairs[min(i, j), max(i, j), q] += 1
        assert sum(self.pairs.values()) == sum(n*n for n in self.counts.values())

    def step(self, v, a):
        w = list(v)
        w[a] = (w[a]+1) % self.L
        return tuple(w)

    def flux(self, c):
        h = 0
        for e in c:
            h ^= self.sign[e]
        return h

    def walks(self, n):
        # Enumerate rooted oriented cyclically nonbacktracking walks at the girth.
        result = Counter()
        def search(root, v, used):
            if len(used) == n:
                if v == root and used[-1] != used[0]:
                    assert len(set(used)) == n
                    result[frozenset(used)] += 1
                return
            for e, w in self.inc[v]:
                if not used or e != used[-1]:
                    search(root, w, used+[e])
        for root in self.inc:
            search(root, root, [])
        assert set(result.values()) == {2*n}
        return tuple(result)

    def independent(self, edges):
        if not edges:
            return 0
        # Include or exclude a link, branching first on maximum conflict.
        e = max(edges, key=lambda f: len(edges & self.conflict[f]))
        rest = edges - {e}
        if not rest & self.conflict[e]:
            return 1+self.independent(rest)
        return max(self.independent(rest), 1+self.independent(rest-self.conflict[e]))

    def polynomial(self, twist):
        """det(I-y A) from signed returns. The seam can be moved by a vertex sign."""
        n = self.L**3
        origin = (0, 0, 0)
        vec = {origin: 1}
        c = [1]
        traces = [0]
        for k in range(1, n+1):
            new = Counter()
            for v, z in vec.items():
                for edge, dest in self.inc[v]:
                    new[dest] += -z if twist & self.sign[edge] else z
            vec = new
            traces.append(n*vec[origin])
            q, r = divmod(-sum(c[k-i]*traces[i] for i in range(1, k+1)), k)
            assert r == 0
            c.append(q)
        assert not any(c[1::2])
        return tuple(c)


@lru_cache(None)
def torus(L):
    return Torus(L)


@lru_cache(None)
def charpoly(L, nbits):
    return torus(L).polynomial((1 << nbits)-1)
