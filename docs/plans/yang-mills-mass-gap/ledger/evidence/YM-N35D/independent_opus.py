#!/usr/bin/env python3
"""Exact quaternion-feature Gram matrices and weighted traces on a 24-point S^3 design.

Points: the 24 unit quaternions consisting of the 8 signed coordinate axes and the
16 points (+-1/2, +-1/2, +-1/2, +-1/2). Their monomial moments through degree 4
equal those of the uniform measure on S^3 (checked exactly at run time).

Coordinates are stored scaled by 2 (integers). Features are stored scaled by 4
(integers). All arithmetic is exact (int / Fraction); no floats are used.
"""
import argparse
import csv
import sys
from fractions import Fraction
from itertools import product

N = 8
LENGTHS = (0, 4, 4, 6, 4, 6, 6, 6)
POWERS = (1, 2, 4, 6)
BETAS = (
    Fraction(0),
    Fraction(1, 10),
    Fraction(1, 2),
    Fraction(1),
    Fraction(11949, 5000),
)
NPTS = 24


# ---------------------------------------------------------------------------
# Quaternions (real component first, Hamilton product), integer coordinates
# ---------------------------------------------------------------------------
def qmul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (
        a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2,
        a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
        a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2,
        a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2,
    )


def qconj(q):
    # For unit quaternions the inverse is the conjugate.
    return (q[0], -q[1], -q[2], -q[3])


def points_scaled():
    """The 24 design points, each scaled by 2 (so every coordinate is an int)."""
    pts = []
    for k in range(4):
        for s in (2, -2):
            v = [0, 0, 0, 0]
            v[k] = s
            pts.append(tuple(v))
    for signs in product((1, -1), repeat=4):
        pts.append(tuple(signs))
    return pts


# ---------------------------------------------------------------------------
# Design verification
# ---------------------------------------------------------------------------
def odd_double_factorial(m):
    """(m-1)!! for even m >= 0, with (-1)!! = 1."""
    r = 1
    k = m - 1
    while k > 1:
        r *= k
        k -= 2
    return r


def uniform_s3_moment(alpha):
    """E[x^alpha] for x uniform on S^3 in R^4."""
    if any(a % 2 for a in alpha):
        return Fraction(0)
    half = sum(alpha) // 2
    num = 1
    for a in alpha:
        num *= odd_double_factorial(a)
    den = 1
    for t in range(half):
        den *= 4 + 2 * t
    return Fraction(num, den)


def verify_points(pts):
    if len(pts) != NPTS or len(set(pts)) != NPTS:
        raise AssertionError("expected 24 distinct points")
    for p in pts:
        if sum(c * c for c in p) != 4:  # scaled by 2 => norm^2 = 4
            raise AssertionError("point not on S^3: %r" % (p,))
    for alpha in product(range(5), repeat=4):
        deg = sum(alpha)
        if deg > 4:
            continue
        total = 0
        for p in pts:
            term = 1
            for c, e in zip(p, alpha):
                term *= c ** e
            total += term
        design = Fraction(total, NPTS * 2 ** deg)
        if design != uniform_s3_moment(alpha):
            raise AssertionError("moment mismatch for alpha=%r" % (alpha,))


# ---------------------------------------------------------------------------
# Beta-independent integer moment table
# ---------------------------------------------------------------------------
def build_moment_table(pts):
    """Group triples by (Re Q1, Re Q2, Re Q3) and accumulate sum F_i F_j.

    With Q = 2q, the integer features F = 4 f are:
      F0 = 4
      F1 = 4 Re Q1
      F2 = 4 Re Q2
      F3 = 2 Re(Q1 Q2^*)
      F4 = 4 Re Q3
      F5 = 2 Re(Q1^* Q3^*)
      F6 = 2 Re(Q2^* Q3)
      F7 =   Re(Q1^* Q3^* Q2)
    """
    conj = [qconj(p) for p in pts]
    table = {}
    for i1, P1 in enumerate(pts):
        c1 = conj[i1]
        for i2, P2 in enumerate(pts):
            c2 = conj[i2]
            F3 = 2 * qmul(P1, c2)[0]
            for i3, P3 in enumerate(pts):
                c3 = conj[i3]
                c1c3 = qmul(c1, c3)
                F = (
                    4,
                    4 * P1[0],
                    4 * P2[0],
                    F3,
                    4 * P3[0],
                    2 * c1c3[0],
                    2 * qmul(c2, P3)[0],
                    qmul(c1c3, P2)[0],
                )
                key = (P1[0], P2[0], P3[0])
                acc = table.get(key)
                if acc is None:
                    acc = [0] * (N * N)
                    table[key] = acc
                for i in range(N):
                    Fi = F[i]
                    base = i * N
                    for j in range(N):
                        acc[base + j] += Fi * F[j]
    return table


# ---------------------------------------------------------------------------
# Gram matrix, C matrix, traces
# ---------------------------------------------------------------------------
def gram(beta, table):
    """S_ij = (1/24^3) sum f_i f_j w(q1) w(q2) w(q3), w(q) = (A + B q0)^2.

    With beta = n/d and q0 = Q0/2:
      A + B q0 = (4d + 2n + n Q0) / (4d)
    """
    n, d = beta.numerator, beta.denominator
    wcache = {}

    def w(x):
        v = wcache.get(x)
        if v is None:
            v = (4 * d + 2 * n + n * x) ** 2
            wcache[x] = v
        return v

    tot = [0] * (N * N)
    for (a, b, c), acc in table.items():
        wt = w(a) * w(b) * w(c)
        for idx in range(N * N):
            v = acc[idx]
            if v:
                tot[idx] += wt * v
    denom = 16 * NPTS ** 3 * (4 * d) ** 6
    return [[Fraction(tot[i * N + j], denom) for j in range(N)] for i in range(N)]


def c_diagonal(beta):
    a = beta / (4 * (1 + beta))
    return [Fraction(1) if L == 0 else a ** L for L in LENGTHS]


def matmul(X, Y):
    return [
        [sum((X[i][k] * Y[k][j] for k in range(N)), Fraction(0)) for j in range(N)]
        for i in range(N)
    ]


def trace(X):
    return sum((X[i][i] for i in range(N)), Fraction(0))


def traces(beta, S):
    c = c_diagonal(beta)
    M = [[c[i] * S[i][j] for j in range(N)] for i in range(N)]
    M2 = matmul(M, M)
    M4 = matmul(M2, M2)
    M6 = matmul(M4, M2)
    return {1: trace(M), 2: trace(M2), 4: trace(M4), 6: trace(M6)}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--gram", required=True, help="output CSV for Gram entries")
    ap.add_argument("--trace", required=True, help="output CSV for traces")
    args = ap.parse_args(argv)

    pts = points_scaled()
    verify_points(pts)
    table = build_moment_table(pts)

    gram_rows = []
    trace_rows = []
    for beta in BETAS:
        S = gram(beta, table)
        for i in range(N):
            for j in range(N):
                if S[i][j] != S[j][i]:
                    raise AssertionError("S not symmetric at beta=%s" % beta)
        T = traces(beta, S)

        if beta == 0:
            for i in range(N):
                for j in range(N):
                    expect = Fraction(1) if i == j else Fraction(0)
                    if S[i][j] != expect:
                        raise AssertionError("Haar S != I at (%d,%d)" % (i, j))
            for p in POWERS:
                if T[p] != 1:
                    raise AssertionError("Haar trace p=%d != 1" % p)

        for i in range(N):
            for j in range(N):
                gram_rows.append((str(beta), str(i), str(j), str(S[i][j])))
        for p in POWERS:
            trace_rows.append((str(beta), str(p), str(T[p])))

    if len(gram_rows) != 320:
        raise AssertionError("expected 320 Gram rows, got %d" % len(gram_rows))
    if len(trace_rows) != 20:
        raise AssertionError("expected 20 trace rows, got %d" % len(trace_rows))

    with open(args.gram, "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(("beta", "i", "j", "S"))
        wr.writerows(gram_rows)
    with open(args.trace, "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(("beta", "p", "trace"))
        wr.writerows(trace_rows)

    print(
        "ok: design moments verified; Haar S=I and traces=1; symmetry holds; "
        "%d Gram rows, %d traces" % (len(gram_rows), len(trace_rows)),
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
