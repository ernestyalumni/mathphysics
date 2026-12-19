#!/usr/bin/env python3
"""
Independent exact-rational reader for a pinned cyclic binary Markov chain exercise.

Per coordinate with rate r, on spins {+1,-1}:
    T_s(x, y) = (1 + r**s * x * y) / 2,  cycle length P,  pin X_0 = X_P = +1.
For t = P // 3 and j in {1, 2}: U_j = X_(t-j), V = X_t, with conditional law
    P(U_j=x, V=y | pin) = T_(t-j)(+1,x) T_j(x,y) T_(P-t)(y,+1) / T_P(+1,+1).

k_j is the squared correlation of (U_j, V), computed from the scalar covariance.
K_j = L_j^* L_j acts on L^2(law of V), with eigenvalues {1, k_j}. This is checked
independently against the explicit 2x2 predictor matrix.

On the product space, eigenvalues are indexed by masks S, with value prod_{i in S} k_{j,i}.
Tags: "full" retains every coordinate, "none" retains none, and "first" (triples only)
retains only coordinate 0. A dropped coordinate is integrated out: its factor becomes the
projection onto constants, so masks touching it get eigenvalue 0. tag_edge is the max
over all nonconstant masks of the tag matrix eigenvalues, including those zeros.
"""

import csv
import sys
from fractions import Fraction
from itertools import product

Q = Fraction(1, 2)
PERIODS = (12, 24, 48)
RATE_SETS = (
    (Fraction(1, 2),),
    (Fraction(3, 4),),
    (Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)),
    (Fraction(1, 2), Fraction(3, 4), Fraction(1, 2)),
)
SPINS = (1, -1)
PIN = 1
MOMENTS = (2, 4, 8)
HEADER = [
    "period", "t", "rates", "tag", "T1", "T2", "T12", "T121", "T122",
    "M2c", "M4c", "M8c", "edge", "tag_edge", "tail", "defect", "tag_bound",
]
ZERO = Fraction(0)
ONE = Fraction(1)


def fsum(values):
    total = Fraction(0)
    for v in values:
        assert isinstance(v, Fraction)
        total += v
    return total


def fprod(values):
    total = Fraction(1)
    for v in values:
        assert isinstance(v, Fraction)
        total *= v
    return total


def kernel(r, s, x, y):
    assert isinstance(r, Fraction) and isinstance(s, int) and s >= 0
    return (ONE + r ** s * x * y) / 2


def chapman_kolmogorov_check(r, a, b):
    # sum_z T_a(x,z) T_b(z,y) == T_(a+b)(x,y)
    for x in SPINS:
        for y in SPINS:
            lhs = fsum(kernel(r, a, x, z) * kernel(r, b, z, y) for z in SPINS)
            assert lhs == kernel(r, a + b, x, y), "Chapman-Kolmogorov failure"


def joint_law(r, period, t, j):
    assert 0 < j < t < period
    chapman_kolmogorov_check(r, t - j, j)
    chapman_kolmogorov_check(r, t, period - t)
    z = kernel(r, period, PIN, PIN)
    assert z > 0
    law = {}
    for x in SPINS:
        for y in SPINS:
            w = kernel(r, t - j, PIN, x) * kernel(r, j, x, y) * kernel(r, period - t, y, PIN)
            law[(x, y)] = w / z
            assert law[(x, y)] > 0, "nonpositive joint mass"
    assert fsum(law.values()) == ONE, "joint law not normalized"
    return law


def squared_correlation(law):
    eu = fsum(x * p for (x, _), p in law.items())
    ev = fsum(y * p for (_, y), p in law.items())
    euv = fsum(x * y * p for (x, y), p in law.items())
    var_u = fsum(x * x * p for (x, _), p in law.items()) - eu ** 2
    var_v = fsum(y * y * p for (_, y), p in law.items()) - ev ** 2
    assert var_u > 0 and var_v > 0, "nonpositive variance"
    cov = euv - eu * ev
    k = cov ** 2 / (var_u * var_v)
    assert 0 < k < 1, "squared correlation outside (0,1)"
    return k, ev


def predictor_eigenvalue(law, ev):
    p_u = {x: fsum(law[(x, y)] for y in SPINS) for x in SPINS}
    p_v = {y: fsum(law[(x, y)] for x in SPINS) for y in SPINS}
    assert all(v > 0 for v in p_u.values()) and all(v > 0 for v in p_v.values())
    assert fsum(p_u.values()) == ONE and fsum(p_v.values()) == ONE
    assert fsum(y * p_v[y] for y in SPINS) == ev

    # L: f(V) -> E[f(V)|U=x]; L^*: g(U) -> E[g(U)|V=y]
    y_given_x = {(x, y): law[(x, y)] / p_u[x] for x in SPINS for y in SPINS}
    x_given_y = {(y, x): law[(x, y)] / p_v[y] for x in SPINS for y in SPINS}
    for x in SPINS:
        assert fsum(y_given_x[(x, y)] for y in SPINS) == ONE, "L not normalized"
    for y in SPINS:
        assert fsum(x_given_y[(y, x)] for x in SPINS) == ONE, "L^* not normalized"

    k_mat = {
        (y, y2): fsum(x_given_y[(y, x)] * y_given_x[(x, y2)] for x in SPINS)
        for y in SPINS for y2 in SPINS
    }
    for y in SPINS:
        assert fsum(k_mat[(y, y2)] for y2 in SPINS) == ONE, "K not normalized"
        for y2 in SPINS:
            assert k_mat[(y, y2)] >= 0
            assert p_v[y] * k_mat[(y, y2)] == p_v[y2] * k_mat[(y2, y)], "K not self-adjoint"

    tr = fsum(k_mat[(y, y)] for y in SPINS)
    det = k_mat[(1, 1)] * k_mat[(-1, -1)] - k_mat[(1, -1)] * k_mat[(-1, 1)]
    lam = tr - 1
    assert det == lam, "K eigenvalues are not {1, lam}"

    # centered terminal function is the nonconstant eigenvector
    f = {y: Fraction(y) - ev for y in SPINS}
    for y in SPINS:
        kf = fsum(k_mat[(y, y2)] * f[y2] for y2 in SPINS)
        assert kf == lam * f[y], "centered function not an eigenvector"
    # constants are fixed
    for y in SPINS:
        assert fsum(k_mat[(y, y2)] for y2 in SPINS) == ONE
    return lam


def coordinate_ks(r, period, t):
    ks = {}
    for j in (1, 2):
        law = joint_law(r, period, t, j)
        k_cov, ev = squared_correlation(law)
        k_op = predictor_eigenvalue(law, ev)
        assert k_cov == k_op, "covariance k disagrees with operator eigenvalue"
        ks[j] = k_cov
    return ks[1], ks[2]


def mask_eigen(ks, mask):
    return fprod(ks[i] for i, m in enumerate(mask) if m)


def tag_retained(tag, n):
    if tag == "full":
        return tuple(True for _ in range(n))
    if tag == "none":
        return tuple(False for _ in range(n))
    if tag == "first":
        assert n == 3
        return tuple(i == 0 for i in range(n))
    raise ValueError(tag)


def tags_for(n):
    if n == 1:
        return ("full", "none")
    if n == 3:
        return ("full", "none", "first")
    raise ValueError(n)


def fmt(v):
    if isinstance(v, int) and not isinstance(v, bool):
        return str(v)
    assert isinstance(v, Fraction), f"non-Fraction value {v!r}"
    return str(v)


def build_rows():
    rows = []
    for period in PERIODS:
        t = period // 3
        for rates in RATE_SETS:
            n = len(rates)
            k1s, k2s = [], []
            for r in rates:
                a, b = coordinate_ks(r, period, t)
                k1s.append(a)
                k2s.append(b)
            masks = list(product((0, 1), repeat=n))
            const = tuple(0 for _ in range(n))
            nonconst = [m for m in masks if m != const]
            e1 = {m: mask_eigen(k1s, m) for m in masks}
            e2 = {m: mask_eigen(k2s, m) for m in masks}
            assert e1[const] == ONE and e2[const] == ONE
            for m in masks:
                assert e1[m] > 0 and e2[m] > 0, "nonpositive product eigenvalue"

            T1 = fsum(e1[m] for m in masks)
            T2 = fsum(e2[m] for m in masks)
            T12 = fsum(e1[m] * e2[m] for m in masks)
            T121 = fsum(e1[m] * e2[m] * e1[m] for m in masks)
            T122 = fsum(e1[m] * e2[m] * e2[m] for m in masks)
            # independent cross-check via factorized traces
            assert T1 == fprod(1 + a for a in k1s)
            assert T2 == fprod(1 + b for b in k2s)
            assert T12 == fprod(1 + a * b for a, b in zip(k1s, k2s))
            assert T121 == fprod(1 + a * a * b for a, b in zip(k1s, k2s))
            assert T122 == fprod(1 + a * b * b for a, b in zip(k1s, k2s))

            mu = {m: (1 + Q) * e1[m] - e2[m] for m in masks}
            assert mu[const] == Q, "constant mode of M is not q"
            mmc = {}
            for p in MOMENTS:
                full_tr = fsum(mu[m] ** p for m in masks)
                mmc[p] = full_tr - Q ** p
                assert mmc[p] == fsum(mu[m] ** p for m in nonconst)
                assert mmc[p] >= 0
            edge = max((mu[m] for m in nonconst), default=ZERO)
            defect = max(edge - Q, ZERO)

            rate_str = ";".join(fmt(r) for r in rates)
            for tag in tags_for(n):
                keep = tag_retained(tag, n)

                def retained(m):
                    return all(keep[i] or not m[i] for i in range(n))

                te1 = {m: (e1[m] if retained(m) else ZERO) for m in masks}
                te2 = {m: (e2[m] if retained(m) else ZERO) for m in masks}
                assert te1[const] == ONE and te2[const] == ONE
                tmu = {m: (1 + Q) * te1[m] - te2[m] for m in masks}
                assert tmu[const] == Q
                tag_edge = max((tmu[m] for m in nonconst), default=ZERO)
                tail = T1 - fsum(te1[m] for m in masks)
                assert tail >= 0, "negative tail"
                if tag == "full":
                    assert tail == 0, "full tag tail nonzero"
                    assert tag_edge == edge
                if tag == "none":
                    assert tag_edge == 0
                    assert tail == T1 - 1
                tag_bound = max(tag_edge + (1 + Q) * tail - Q, ZERO)

                rows.append([
                    period, t, rate_str, tag, T1, T2, T12, T121, T122,
                    mmc[2], mmc[4], mmc[8], edge, tag_edge, tail, defect, tag_bound,
                ])
    return rows


def main():
    rows = build_rows()
    out = [[fmt(v) if not isinstance(v, str) else v for v in row] for row in rows]
    assert len(out) == 30, f"expected 30 rows, got {len(out)}"
    assert len({tuple(r) for r in out}) == 30, "rows not unique"
    assert len({(r[0], r[2], r[3]) for r in out}) == 30, "row keys not unique"
    for r in out:
        assert len(r) == len(HEADER)
        for cell in r[4:]:
            assert "." not in cell and "e" not in cell.lower(), "float-like output"
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(out)


if __name__ == "__main__":
    main()
