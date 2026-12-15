"""L3b. Cubical Wilson surface contraction and electric inverse intervals."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement
from math import factorial as fact, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"facegram"))
from primary import states, key
from cubeio import check

BETAS = tuple(map(F, ("1/2", "1", "3/2", "2", "9/4", "11949/5000", "5/2", "11/4", "3", "4")))
W = 10**80
H = 10**45


def upper(a, b):
    return -((-a)//b)


def coefficients(beta, maximum=28, links=6):
    t = beta/2
    e = sum(beta**j/fact(j) for j in range(161))
    ehi = e+2*beta**161/fact(161)
    check(0 < beta <= 4 and 2*beta < 162 and 2*t*t < 82*83, "series ratios")
    c, b = [], []
    for i in range(maximum+1):
        terms = [t**(2*j+i)/(fact(j)*fact(j+i+1)) for j in range(82)]
        z = sum(terms[:-1])
        zh = z+2*terms[-1]
        c.append(((W*(i+1)*z/ehi).__floor__(), (W*(i+1)*zh/e).__ceil__()))
        if i == 0:
            g, gh = z, zh
            b.append((W, W))
        elif i <= links:
            b.append(((W*z/gh).__floor__(), (W*zh/g).__ceil__()))
    check(all(0 <= x <= y for x, y in c), "radial coefficients")
    check(all(0 < x <= y <= W for x, y in b), "electric coefficients")
    return c, b


def fuse(i, j):
    return range(abs(i-j), i+j+1, 2)


def orbit_pairs():
    groups = defaultdict(list)
    for s in states():
        groups[key(s)].append(s)
    # Fix the first representative by simultaneous symmetry of the pair.
    pairs = {}
    for k, l in combinations_with_replacement(sorted(groups), 2):
        s = groups[k][0]
        counts = Counter(tuple(sorted(tuple(sorted(p)) for p in zip(s, t))) for t in groups[l])
        pairs[k, l] = {sig: n*len(groups[k]) for sig, n in counts.items()}
    return pairs


def radial(c):
    @lru_cache(None)
    def weight(a, b, j, sign):
        return sum(c[i][sign] for r in fuse(a, b) for i in fuse(j, r))

    @lru_cache(None)
    def form(sig):
        low, high = 0, 1
        for j in range(25):
            den = (j+1)**4 * W**6
            low += H*prod(weight(a, b, j, 0) for a, b in sig)//den
            high += upper(H*prod(weight(a, b, j, 1) for a, b in sig), den)
        return low, high
    return form


def inverse(b, data):
    low = high = 0
    for u, p, q in data:
        a = H*W**12*p
        d = [q*prod(b[i][k] for i in u) for k in (0, 1)]
        low += min(a//n for n in d)
        high += max(upper(a, n) for n in d)
    return low, high


def build(path):
    check(2*H*(9*F(2**21, fact(21)))**6 < 1, "sphere tail")
    table = defaultdict(list)
    for row in Path(path).read_text().splitlines():
        k, l, u, p, q = row.split()
        table[k, l].append((tuple(map(int, u)), int(p), int(q)))
    pairs = orbit_pairs()
    check(set(table) <= set(pairs) and len(pairs) == 561, "keys")
    for t, beta in enumerate(BETAS):
        c, b = coefficients(beta)
        f = radial(c)
        for (k, l), counts in pairs.items():
            L, U = (sum(n*f(sig)[i] for sig, n in counts.items()) for i in (0, 1))
            X, Y = inverse(b, table[k, l])
            check(0 <= L <= U and X <= Y, "intervals")
            print(t, k, l, L, U, X, Y)


if __name__ == "__main__":
    build(sys.argv[1])
