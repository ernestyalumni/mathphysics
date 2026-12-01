"""Exact finite endpoint-affinity, revealed-coordinate, and rank-one controls."""
from fractions import Fraction as F
from itertools import product
from math import isqrt, prod


def root(x):
    y = F(isqrt(x.numerator), isqrt(x.denominator))
    if y*y != x:
        raise ValueError("registered control left the rational square class")
    return y


def prefixes(row, states, k):
    out = {}
    for y, p in zip(states, row):
        key = y[:k]
        out[key] = out.get(key, 0) + p
    return out


def check(kind, m, a, b):
    states = list(product((0, 1), repeat=m))
    if kind == "parity":
        A = [[F(a if (sum(x)-sum(y))%2 == 0 else b) for y in states] for x in states]
    else:
        A = [[F(prod(a if i == j else b for i,j in zip(x,y))) for y in states] for x in states]
    # A is symmetric positive semidefinite: an independent product of positive two-state
    # matrices, or the sum of the constant and parity character projections.
    mass = [sum(v*v for v in row) for row in A]
    Z = sum(mass)
    h = [z/Z for z in mass]
    p = [[v*v/z for v in row] for row,z in zip(A,mass)]
    cards = range(len(states))
    Q = P = exact_sum = upper_sum = F(0)
    lost = [F(0) for _ in range(m)]
    for i,j in product(cards, repeat=2):
        weight = h[i]*h[j]
        H = sum(root(x*y) for x,y in zip(p[i],p[j]))
        Q += weight*H
        P += weight*H*H
        for k in range(m):
            f,g = (prefixes(p[u], states, k) for u in (i,j))
            ff,gg = (prefixes(p[u], states, k+1) for u in (i,j))
            for z in f:
                next_H = sum(root(ff[z+(v,)]*gg[z+(v,)]/(f[z]*g[z])) for v in (0,1))
                amt = weight*root(f[z]*g[z])*(1-next_H)
                lost[k] += amt
                exact_sum += amt
                upper_sum += weight*f[z]*(1-next_H)
    purity = sum(sum(A[i][l]*A[l][j] for l in cards)**2 for i,j in product(cards, repeat=2))/Z**2
    assert purity == P and Q*Q <= P <= Q and 1-Q == exact_sum <= upper_sum
    if kind == "parity":
        assert all(v == 0 for v in lost[:-1]) and lost[-1] == 1-Q
    print(kind, m, a, b, P, Q, exact_sum, upper_sum, sep="\t")


if __name__ == "__main__":
    print("kernel\tbits\ta\tb\tpurity\tmean_affinity\tprefix_loss\tone_slab_upper")
    for kind in ("parity","product"):
        for m in (1,2,3,4):
            for a,b in ((1,1),(2,1),(3,1)):
                check(kind,m,a,b)
    # A is the product of rank-one projectors onto f. All true purities are 1.
    overlap = F(3,5)*F(5,13)+F(4,5)*F(12,13)
    print("rank_one_sites\ttrue_purity\ttrial_residual")
    for sites in (1,8,64):
        print(sites, 1, 1-overlap**(2*sites), sep="\t")
