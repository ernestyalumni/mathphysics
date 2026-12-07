"""Exact local Gaussian-to-one-site ratios from tree-gauge chord coordinates."""
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "YM-R83c"))
from projective_checks import det


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def select_independent(rows):
    pivots, selected = {}, []
    for original in rows:
        row = list(map(Fraction, original))
        for index, pivot in sorted(pivots.items()):
            scale = row[index]
            row = [x - scale * y for x, y in zip(row, pivot)]
        index = next((i for i, value in enumerate(row) if value), None)
        if index is not None:
            scale = row[index]
            pivots[index] = [x / scale for x in row]
            selected.append(original)
    return selected


def squared_volume(columns):
    return det([[dot(a, b) for b in columns] for a in columns])


def check(extents, tree_order, expected_square):
    sites = list(product(*(range(n) for n in extents)))
    edges = [(s, i) for s in sites for i in range(4)]
    index = {e: k for k, e in enumerate(edges)}

    def advance(s, i):
        y = list(s)
        y[i] = (y[i] + 1) % extents[i]
        return tuple(y)

    curls = []
    for s in sites:
        for i, j in combinations(range(4), 2):
            row = [0] * len(edges)
            for e, sign in (((s, i), 1), ((advance(s, i), j), 1),
                            ((advance(s, j), i), -1), ((s, j), -1)):
                row[index[e]] += sign
            curls.append(row)

    # Route each site to the root by a fixed path in a spanning tree.
    parent = {}
    for s in sites[1:]:
        i = next(i for i in tree_order if s[i])
        y = list(s)
        y[i] -= 1
        parent[s] = (tuple(y), i)
    tree = set(parent.values())
    chords = [e for e in edges if e not in tree]

    def tree_projection(cochain):
        potential = {sites[0]: 0}
        for s in sites[1:]:
            e = parent[s]
            potential[s] = potential[e[0]] + cochain[index[e]]
        return [cochain[index[s, i]] + potential[s] - potential[advance(s, i)]
                for s, i in chords]

    constant = [[int(i == j) for _, i in edges] for j in range(4)]
    normal = select_independent(curls)
    assert len(normal) == 3 * (len(sites) - 1)
    projected_normal = [tree_projection(c) for c in normal]
    chart_squared = squared_volume([tree_projection(c) for c in constant] + projected_normal)
    chord_curls = [[c[index[e]] for e in chords] for c in curls]
    gaussian_columns = [[dot(f, c) for f in chord_curls] for c in projected_normal]
    for field, values in zip(normal, gaussian_columns):
        assert values == [dot(f, field) for f in curls]
    hessian = squared_volume(gaussian_columns)
    w = len(sites)
    # Three colors; the four-direction critical integral carries W^{-3}.
    ratio_squared = Fraction(chart_squared, hessian) ** 3 / w**6
    assert ratio_squared == expected_square
    print(extents, "tree order", tree_order, "chords", len(chords),
          "chart^2", chart_squared, "normal Hessian", hessian,
          "squared coefficient ratio to one-site", ratio_squared)


if __name__ == "__main__":
    check((1, 1, 1, 2), (0, 1, 2, 3), Fraction(1, 512))
    for order in ((0, 1, 2, 3), (3, 2, 1, 0)):
        check((2, 2, 1, 1), order, Fraction(1, 2**36))
