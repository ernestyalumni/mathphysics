"""Cross-check the open cube curl spectrum with integer incidence determinants."""
from collections import Counter
from itertools import product
from math import prod


def determinant(matrix):
    # All shifted Gram matrices below are positive definite.
    a = [row[:] for row in matrix]
    prev = 1
    for k in range(len(a)-1):
        pivot = a[k][k]
        assert pivot > 0
        for i in range(k+1, len(a)):
            for j in range(k+1, len(a)):
                num = pivot*a[i][j]-a[i][k]*a[k][j]
                assert num % prev == 0
                a[i][j] = num//prev
        prev = pivot
    return a[-1][-1]


def step(p, axis):
    return tuple(x+int(i == axis) for i, x in enumerate(p))


def curl_gram(length):
    vertices = list(product(range(length+1), repeat=3))
    edges = {(p, axis): None for p in vertices for axis in range(3) if p[axis] < length}
    edges = {edge: i for i, edge in enumerate(edges)}
    gram = [[0]*len(edges) for _ in edges]
    for p in vertices:
        for a, b in ((0, 1), (0, 2), (1, 2)):
            if p[a] == length or p[b] == length:
                continue
            boundary = [(edges[p, a], 1), (edges[step(p, a), b], 1),
                        (edges[step(p, b), a], -1), (edges[p, b], -1)]
            for i, u in boundary:
                for j, v in boundary:
                    gram[i][j] += u*v
    return gram


for length, interval_values in [(1, [0, 2]), (2, [0, 1, 3])]:
    gram = curl_gram(length)
    spectrum = Counter({0: (length+1)**3-1})
    for ks in product(interval_values, repeat=3):
        active = sum(k != 0 for k in ks)
        if active >= 2:
            spectrum[sum(ks)] += active-1
    assert sum(spectrum.values()) == len(gram)
    assert spectrum[min(k for k in spectrum if k > 0)] == 3
    for shift in (1, 2, 3):
        shifted = [[v+shift*int(i == j) for j, v in enumerate(row)]
                   for i, row in enumerate(gram)]
        assert determinant(shifted) == prod((shift+k)**n for k, n in spectrum.items())
    print(f"L={length} edges={len(gram)} gradient-kernel={spectrum[0]} "
          f"positive-spectrum={sorted((k, n) for k, n in spectrum.items() if k)}: "
          "three shifted determinants agree")
