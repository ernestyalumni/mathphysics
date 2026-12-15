from itertools import combinations_with_replacement as cwr
from math import factorial
from collections import Counter

def eid(v, a):
    return 3 * v + a

squares = []
for v in range(8):
    for a, b in ((0, 1), (0, 2), (1, 2)):
        squares.append(frozenset([eid(v, a), eid(v ^ (1 << a), b), eid(v ^ (1 << b), a), eid(v, b)]))
assert len(squares) == 24 and all(len(s) == 4 for s in squares)

L = [frozenset([eid(2 * j, 0), eid(2 * j + 1, 0)]) for j in range(4)]

for h in range(-1, 4):
    target = frozenset() if h == -1 else (L[0] ^ L[h])
    for k in (2, 4):
        for t in cwr(range(24), k):
            s = frozenset()
            for i in t:
                s = s ^ squares[i]
            if s == target:
                w = factorial(k)
                for c in Counter(t).values():
                    w //= factorial(c)
                print("cell", h, k, w, *t)

def poss(j, r):
    base = [0] * 24
    for e in L[j]:
        base[e] = 1
    occ = [e for e in squares[r] if base[e] == 1]
    for e in squares[r]:
        base[e] += 1
    res = set()
    if len(occ) == 1:
        for val in (0, 2):
            x = list(base)
            x[occ[0]] = val
            res.add(tuple(x))
    else:
        res.add(tuple(base))
    for x in res:
        assert len(x) == 24 and all(0 <= y <= 2 for y in x)
    return res

P = {(j, r): poss(j, r) for j in range(4) for r in range(24)}

for h in range(4):
    for r in range(24):
        for l in range(24):
            common = P[(0, r)] & P[(h, l)]
            for vec in sorted(common):
                print("paths", h, r, l, vec.count(1), vec.count(2))
