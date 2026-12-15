"""L3c. Higher face characters via the signed fundamental action."""
from array import array
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod, factorial as fact, lcm
from struct import unpack
import sys

L = lcm(*range(1, 16))**4
STEPS = tuple(product((-1, 1), repeat=4))


def check(ok, note):
    if not ok:
        raise ValueError(note)


def population(path):
    with open(path, "rb") as raw:
        n, = unpack("<Q", raw.read(8))
        check(n == 798849, "wide counts")
        words = array("Q")
        words.fromfile(raw, n)
        if sys.byteorder != "little":
            words.byteswap()
    result = []
    for w in words:
        j = tuple((w >> (4*e)) & 15 for e in range(12))
        if sum(j) <= 28:
            check(max(j) <= 7, "maximum")
            result.append(j)
    check(len(result) == 99784, "degree 28")
    return result


def project(j, axis=0, side=0):
    a, b, c = 4*axis, 4*((axis+1) % 3), 4*((axis+2) % 3)
    return j[a:a+4], (j[b+2*side], j[b+2*side+1], j[c+side], j[c+side+2])


def faces(words):
    data = defaultdict(set)
    for j in words:
        r, x = project(j)
        data[r].add(x)
    for axis, side in product(range(3), range(2)):
        other = defaultdict(set)
        for j in words:
            r, x = project(j, axis, side)
            other[r].add(x)
        check(data == other, ("axis", axis, side))
    return data


def channels(x, w):
    low = [abs(i-j) for i, j in zip(x, w)]
    if len({m & 1 for m in low}) > 1:
        return ()
    a, b = max(low), min(i+j for i, j in zip(x, w))
    return range(a, b+1, 2)


def metric(r, x):
    d = 1
    for v, c in enumerate(r):
        a, b = x[v//2], x[2+v%2]
        h = (a+b+c)//2
        check(2*h == a+b+c and max(a, b, c) <= h, "corner")
        d *= fact(h+1)*fact(h-a)*fact(h-b)*fact(h-c)
    return F(prod(i+1 for i in x), d)


@lru_cache(None)
def corner(a, b, c, da, db):
    h = (a+b+c)//2
    x, y, z = h-c, h-a, h-b
    check(2*h == a+b+c and min(x, y, z) >= 0, "admissibility")
    if da == db == 1:
        return (x+1)*(h+2)
    if da > 0:
        return -(z+1) if y else 0
    if db > 0:
        return y+1 if z else 0
    return int(x != 0)


class Action:
    def __init__(self, r):
        self.r = r
        self.arcs = {}

    def moves(self, x):
        if x in self.arcs:
            return self.arcs[x]
        ans = []
        for d in STEPS:
            w = tuple(a+b for a, b in zip(x, d))
            if min(w) < 0 or max(w) > 14:
                continue
            p = 1
            for v, c in enumerate(self.r):
                u, t = v//2, 2+v%2
                p *= corner(x[u], x[t], c, d[u], d[t])
                if p == 0:
                    break
            if p:
                q = prod(i+1 for i in w)
                check(L % q == 0, "integer scale")
                ans.append((w, p*(L//q), max(w)))
        self.arcs[x] = ans
        return ans

    def generate(self, x, admissible):
        # Integer column represents L^s times the rational character column.
        maximum = max(s for vals in admissible.values() for s in vals)
        previous, now = {}, {x: 1}
        for s in range(maximum+1):
            for w, a in now.items():
                if w in admissible:
                    check(s in admissible[w], ("forbidden", self.r, x, w, s))
            yield now
            if s == maximum:
                break
            limit = min(14, 7+maximum-(s+1))
            nxt = defaultdict(int)
            for u, a in now.items():
                for w, p, k in self.moves(u):
                    if k <= limit:
                        nxt[w] += a*p
            for u, a in previous.items():
                if max(u) <= limit:
                    nxt[u] -= L*L*a
            previous, now = now, {w: p for w, p in nxt.items() if p}


def digits(x):
    return "".join(map(str, x))


def build(path):
    data = faces(population(path))
    total = zero = fraction = changed = negative = 0
    last = 0
    for r, ext in sorted(data.items()):
        operator = Action(r)
        norms = {x: metric(r, x) for x in ext}
        pending = {}
        for x in sorted(ext):
            allowed = {w: channels(x, w) for w in ext}
            result = defaultdict(list)
            for s, col in enumerate(operator.generate(x, allowed)):
                for w, vals in allowed.items():
                    if s not in vals:
                        continue
                    p = col.get(w, 0)
                    if w < x:
                        check(p*norms[w] == pending.pop((w, x, s)), "signed reverse")
                        continue
                    if w > x:
                        pending[x, w, s] = p*norms[w]
                    square = F(p*p, L**(2*s))*norms[w]/norms[x]
                    check(0 <= square <= 1, "one-link norm")
                    check(s or x == w and square == 1, "identity")
                    check(any(r) or square == 1, "pure character")
                    if s == 1 and p and norms[w] != norms[x]:
                        changed += 1
                    total += 1
                    zero += square == 0
                    fraction += 0 < square < 1
                    negative += p < 0
                    last = max(last, s)
                    result[w].append((s, square))
            for w in sorted(result):
                for s, q in result[w]:
                    print(digits(r), digits(x), digits(w), s, q.numerator, q.denominator)
        check(not pending, "unpaired data")
    check(changed > 0, "test on missing metric")
    print("connectors", len(data), "patterns", sum(map(len, data.values())),
          "entries", total, "zeros", zero, "strict", fraction, "negative signs", negative,
          "metric controls", changed, "last", last, file=sys.stderr)


if __name__ == "__main__":
    build(sys.argv[1])
