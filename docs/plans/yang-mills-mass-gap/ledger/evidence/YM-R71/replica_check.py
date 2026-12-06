"""Exact periodic S3 slab test, using integer matrices and fractions from the standard library."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import lcm, prod


def mm(a, b):
    columns = tuple(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in columns] for row in a]


def add(a, b):
    return [[x + y for x, y in zip(row, col)] for row, col in zip(a, b)]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def compose(mats):
    out = eye(len(mats[0]))
    for mat in mats:
        out = mm(out, mat)
    return out


group = tuple(permutations(range(3)))
mul = [[group.index(tuple(g[h[i]] for i in range(3))) for h in group] for g in group]
inv = [row.index(0) for row in mul]
conj = [[mul[mul[h][x]][inv[h]] for x in range(6)] for h in range(6)]
states = list(product(range(6), repeat=2))
orbits = sorted({tuple(sorted({states.index((conj[h][x], conj[h][y])) for h in range(6)}))
                 for x, y in states})
assert len(orbits) == 11
ns = len(orbits)
widths = (2, 3, 2, 3, 2)
n = len(widths)
# The single-link jump is keep the current link with probability 1/2, else redraw Haar.
# The numbers below are normalized probabilities multiplied by 12^2.
base = [[prod(7 if u == v else 1 for u, v in zip(x, y)) for y in states] for x in states]
potential = [1 + int(mul[a][b] != mul[b][a]) for a, b in states]
bare = [[potential[i] * v for v in row] for i, row in enumerate(base)]


def project(matrix):
    # Terminal spatial links plus one shared S3 vertex gauge on this interface;
    # trace on invariant functions equals the physical trace.
    return [[sum(matrix[source[0]][j] for j in target) for target in orbits] for source in orbits]


@lru_cache(None)
def slab(w):
    free, full = compose([base] * w), compose([bare] * w)
    entries = [[[F(0) for _ in orbits] for _ in orbits] for _ in range(8)]
    for i, source in enumerate(orbits):
        x_index = source[0]
        x = states[x_index]
        for j, target in enumerate(orbits):
            for y_index in target:
                y = states[y_index]
                d = [F(5 if u == v else -1, 2**w) for u, v in zip(x, y)]
                bundle = F(full[x_index][y_index], free[x_index][y_index]) - 1
                for mask in range(8):
                    value = prod(v for k, v in enumerate(d + [bundle]) if mask >> k & 1)
                    entries[mask][i][j] += F(value, len(states))
    den = lcm(*(x.denominator for matrix in entries for row in matrix for x in row))
    mats = [[[int(x * den) for x in row] for row in matrix] for matrix in entries]
    poly = [[[sum(mats[mask][i][j] for mask in range(8) if mask.bit_count() == degree)
              for j in range(ns)] for i in range(ns)] for degree in range(4)]
    return den, mats, poly


def partition_series(series_widths, cap):
    poly = [eye(ns)]
    den = 1
    for w in series_widths:
        scale, _, local = slab(w)
        nxt = [None] * (min(cap, len(poly) + 2) + 1)
        for k, term in enumerate(poly):
            for j, mat in enumerate(local[:cap - k + 1]):
                q = mm(term, mat)
                nxt[k + j] = q if nxt[k + j] is None else add(nxt[k + j], q)
        poly = nxt
        den *= scale
    out = [F(tr(q), den) for q in poly]
    assert out[0] == 1
    return out


def log_series(z):
    out = [F(0)]
    for k in range(1, len(z)):
        correction = sum((j * out[j] * z[k - j] for j in range(1, k)), F(0))
        out.append(z[k] - correction / k)
    return out


def specialize(w, z):
    scale, _, local = slab(w)
    d, v = z.denominator, z.numerator
    mat = [[sum(local[k][i][j] * v**k * d**(3 - k) for k in range(4))
            for j in range(ns)] for i in range(ns)]
    return scale * d**3, mat


def projected_leading(masks):
    # On the wedge of two copies, the leading one-slab block is the restriction
    # of its derivative to the complement of constants.
    size = len(states)
    complement = [[size * int(i == j) - len(orbits[j]) for j in range(ns)] for i in range(ns)]
    factors, den = [], 1
    for w, mask in zip(widths, masks):
        scale, mats, poly = slab(w)
        derivative = poly[1] if mask is None else mats[mask]
        factors.append(mm(mm(complement, derivative), complement))
        den *= scale * size**2
    return F(2 * tr(compose(factors)), den)


def moment(series_widths, pattern):
    by_slab = [0] * len(series_widths)
    for j, mark in pattern:
        by_slab[j % len(by_slab)] |= mark
    mats = [slab(w)[1][mask] for w, mask in zip(series_widths, by_slab)]
    return F(tr(compose(mats)), prod(slab(w)[0] for w in series_widths))


def cumulant(series_widths, pattern):
    @lru_cache(None)
    def calc(mask):
        points = tuple(p for j, p in enumerate(pattern) if mask >> j & 1)
        value = moment(series_widths, points)
        if not mask:
            return F(1)
        # Partition the labels by the connected block containing their lowest bit.
        anchor = mask & -mask
        part = (mask - 1) & mask
        while part:
            if part & anchor:
                rest = tuple(p for j, p in enumerate(pattern) if (mask ^ part) >> j & 1)
                value -= calc(part) * moment(series_widths, rest)
            part = (part - 1) & mask
        return value
    return calc((1 << len(pattern)) - 1)


def main():
    zs, zd = (partition_series(ws, n + 1) for ws in (widths, widths * 2))
    ls, ld = log_series(zs), log_series(zd)
    delta = [2 * a - b for a, b in zip(ls, ld)]
    assert all(x == 0 for x in delta[:n])
    assert all(x != 0 for x in ls[1:n])
    assert delta[n] == projected_leading([None] * n) != 0
    print("S3 simultaneous-conjugacy orbits", len(orbits), "widths", widths)
    print("short log coefficients 1..4", *ls[1:n])
    print("2 short log - double log, coefficients 0..5", *delta[:n + 1])
    print("independent antisymmetric leading trace", projected_leading([None] * n))

    local = ((-1, 4), (0, 1), (0, 4), (1, 4))
    adjacent = cumulant(widths, local)
    assert adjacent == cumulant(widths * 2, local) != 0
    assert cumulant(widths, ((0, 4), (2, 4))) == 0
    winding = tuple((j, 1) for j in range(n))
    wrapped = cumulant(widths, winding)
    assert wrapped == F(2, 2**sum(widths))
    assert cumulant(widths * 2, winding) == 0
    assert 2 * wrapped == projected_leading([1] * n)
    print("cross-cut local mixed cumulant", adjacent, "on both periods")
    print("disconnected bundle cumulant 0")
    print("first winding single-link cumulant: base", wrapped, "double path", 0)

    marks = (F(2, 3), F(-1, 4), F(3, 5), F(-2, 5), F(1, 3))
    for cut in range(n):
        matrices = [specialize(w, F(0) if i == cut else z)[1]
                    for i, (w, z) in enumerate(zip(widths, marks))]
        whole = compose(matrices)
        assert whole[0][0] and all(whole[0][0] * whole[i][j] == whole[i][0] * whole[0][j]
                                   for i in range(ns) for j in range(ns))
        assert tr(mm(whole, whole)) == tr(whole)**2
    print("five independent rational slab-mark specializations: every single cut gives exact factorization")

    den = prod(slab(w)[0] for w in widths)
    at_one = F(tr(compose([[[sum(p[i][j] for p in slab(w)[2]) for j in range(ns)]
                            for i in range(ns)] for w in widths])), den)
    fine = F(tr(compose([project(bare)] * sum(widths))), 144**sum(widths))
    fine_full = compose([bare] * sum(widths))
    wrong = F(tr(fine_full), 144**sum(widths))
    twisted = F(sum(fine_full[i][states.index((conj[h][a], conj[h][b]))]
                    for i, (a, b) in enumerate(states) for h in range(6)), 6 * 144**sum(widths))
    assert at_one == fine == twisted != wrong
    print("full interaction partition: slab = fine gauge-projected", fine)
    print("omitting interface gauge projections gives", wrong)


if __name__ == "__main__":
    main()
