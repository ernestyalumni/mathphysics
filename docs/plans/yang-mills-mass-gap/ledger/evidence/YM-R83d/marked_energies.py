"""Exact marked derivatives using all labeled spanning trees of four vertices."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


EDGES = tuple(combinations(range(4), 2))
PAIRS = tuple(combinations(range(6), 2))


def trees():
    for labels in combinations(range(6), 3):
        degree = Counter(i for e in labels for i in EDGES[e])
        # A simple graph on four vertices with three distinct edges and
        # no isolated vertex is connected and acyclic.
        if len(degree) == 4:
            yield labels, tuple(degree[i] - 1 for i in range(4))


TREES = tuple(trees())


def sphere_moment(powers):
    # Squared components of a uniform S^3 vector are Dirichlet(1/2,...,1/2).
    numerator = prod(2*j + 1 for power in powers for j in range(power))
    denominator = prod(4 + 2*j for j in range(sum(powers)))
    return F(numerator, denominator)


def critical_derivatives():
    first = [sum(sphere_moment(p) for labels, p in TREES if a in labels)
             for a in range(6)]
    covariance = {}
    for a, b in PAIRS + tuple((e, e) for e in range(6)):
        uv = sum(sphere_moment(tuple(x+y for x,y in zip(p,q)))
                 for left,p in TREES if a in left
                 for right,q in TREES if b in right)
        mixed = sum(sphere_moment(p) for labels,p in TREES
                    if a != b and a in labels and b in labels)
        covariance[a,b] = 2*uv - mixed - first[a]*first[b]
        common = len(set(EDGES[a]) & set(EDGES[b]))
        assert covariance[a,b] == (F(-1,12),F(1,24),F(5,12))[common]
    assert first == [F(1,2)]*6
    return first,covariance


CIRCLE = {
    2: (0,4),
    3: (0,3,3),
    4: (0,2,4,2),
    6: (0,1,3,4,3,1),
}


def box(extents):
    first, covariance = critical_derivatives()
    for u, multiplicity in Counter(product(*(CIRCLE[n] for n in extents))).items():
        total = sum(u)
        if not total:
            continue
        z = tuple(F(v,total) for v in u)
        weights = [(labels,prod(v**p for v,p in zip(z,powers)))
                   for labels,powers in TREES]
        assert sum(value for _,value in weights) == 1
        du = [sum(value for labels,value in weights if a in labels) for a in range(6)]
        for a,(i,j) in enumerate(EDGES):
            assert du[a] == z[i]+z[j]
            first[a] += F(3*multiplicity,2)*du[a]
        for a,b in covariance:
            mixed = sum(value for labels,value in weights if a != b and a in labels and b in labels)
            d2 = du[a]*du[b] - mixed
            symmetric_difference = set(EDGES[a]) ^ set(EDGES[b])
            if a == b:
                target = du[a]**2
            elif len(symmetric_difference) == 2:
                target = prod(z[i] for i in symmetric_difference)
            else:
                target = 0
            assert d2 == target
            covariance[a,b] += F(3*multiplicity,2)*d2
    w = prod(extents)
    alpha = F(9*w-3,2)
    assert sum(first) == alpha
    assert sum(v*(1 if a==b else 2) for (a,b),v in covariance.items()) == alpha
    for (a,b),value in covariance.items():
        if not set(EDGES[a]) & set(EDGES[b]):
            assert value == F(-1,12)
    hessian = tuple(-1+2*v/(3*w) for v in first)
    print(extents, "W", w, "spatial/temporal total orientation means",
          first[0], first[2], "source Hessians / beta", hessian[0], hessian[2],
          "sum and variance", alpha, "complementary covariance", covariance[0,5])


if __name__ == "__main__":
    assert len(TREES) == 16
    for extent in ((4,4,4,2), (6,6,6,3), (4,4,4,4)):
        box(extent)
