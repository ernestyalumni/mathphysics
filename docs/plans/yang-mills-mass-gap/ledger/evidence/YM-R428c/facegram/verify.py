"""L3a. Independent Haar contraction on the six faces of a sphere."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path


def demand(x, reason):
    if not x:
        raise ValueError(reason)


def groups():
    out = defaultdict(list)
    for s in product("012", repeat=6):
        if sum(map(int, s)) > 6:
            continue
        pairs = zip(s[::2], s[1::2])
        k = "".join(sorted("".join(sorted(p)) for p in pairs))
        out[k].append(tuple(map(int, s)))
    return out


def fusion(s, t):
    # Intersect all six allowed channels at once.
    a, b = 0, 4
    parity = (s[0]+t[0]) & 1
    for i, j in zip(s, t):
        if (i+j) % 2 != parity:
            return ()
        a, b = max(a, abs(i-j)), min(b, i+j)
    return range(a, b+1, 2)


def check():
    raw = Path("primary.txt").read_bytes()
    demand(raw == Path("other.txt").read_bytes(), "paired records")
    groups_by_key = groups()
    keys = sorted(groups_by_key)
    gram = defaultdict(F)
    seen = set()
    negative = 0
    for line in raw.decode().splitlines():
        k, l, u, a, b = line.split()
        demand(k in groups_by_key and l in groups_by_key and k <= l, "key")
        demand(len(u) == 12 and sorted(u) == list(u) and sum(map(int, u)) <= 24,
               "word signature")
        q = F(int(a), int(b))
        demand(q != 0 and (q.numerator, q.denominator) == (int(a), int(b)), "rational")
        demand((k, l, u) not in seen, "duplicate")
        seen.add((k, l, u))
        gram[k, l] += q
        negative += q < 0
    print("matched coefficients", len(seen), "negative", negative)
    print("products", sum(map(len, groups_by_key.values())), "orbits", len(keys))
    n = len(keys)
    M = [[F(0)]*n for _ in keys]
    zeros = 0
    for i, k in enumerate(keys):
        for j in range(i, n):
            l = keys[j]
            counts = [0]*5
            for s in groups_by_key[k]:
                for t in groups_by_key[l]:
                    for a in fusion(s, t):
                        counts[a] += 1
            q = sum(F(c, (a+1)**4) for a, c in enumerate(counts))
            demand(q == gram[k, l], ("surface", k, l))
            zeros += not q
            M[i][j] = M[j][i] = q
    print("sphere comparisons", n*(n+1)//2, "zero", zeros)
    demand(gram["000000", "111111"] == F(1, 16) != 1, "dimension counterexample")
    print("constant versus six fundamentals", gram["000000", "111111"], "wrong value 1")
    for i in range(n):
        demand(M[i][i] > 0, ("pivot", i))
        for j in range(i+1, n):
            if M[i][j]:
                r = M[i][j]/M[i][i]
                for k in range(j, n):
                    M[j][k] -= r*M[i][k]
    print("positive pivots", n)


if __name__ == "__main__":
    check()
