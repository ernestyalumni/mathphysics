#!/usr/bin/env python3
"""
Exact Haar integrals of h^2 * f_i f_j f_k f_l over three independent unit
quaternions (Hamilton convention, real component first).

Outputs CSV on stdout:  beta,i,j,k,l,moment
Verification messages go to stderr; any failed check aborts with exit code 1.
"""
import sys
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import lcm

# ---------------------------------------------------------------------------
# Sparse integer polynomials in 12 variables (q_a component c -> var 4a+c).
# Monomials are packed into one int: 4 bits per variable exponent, so the
# product of monomials is integer addition of their keys.
# ---------------------------------------------------------------------------
BITS = 4
NIB = (1 << BITS) - 1
NQ = 3
CHUNK = 4 * BITS
CHUNK_MASK = (1 << CHUNK) - 1
MAXE = 4  # max exponent of any single variable in a product of four features


def var(a, c):
    return {1 << (BITS * (4 * a + c)): 1}


def pmul(A, B):
    R = {}
    get = R.get
    for ka, ca in A.items():
        for kb, cb in B.items():
            k = ka + kb
            v = get(k, 0) + ca * cb
            if v:
                R[k] = v
            else:
                R.pop(k, None)
    return R


def lin(terms):
    R = {}
    for s, p in terms:
        for k, v in p.items():
            nv = R.get(k, 0) + s * v
            if nv:
                R[k] = nv
            else:
                R.pop(k, None)
    return R


def pneg(p):
    return {k: -v for k, v in p.items()}


# ---------------------------------------------------------------------------
# Quaternions with polynomial components
# ---------------------------------------------------------------------------
def qmul(A, B):
    a0, a1, a2, a3 = A
    b0, b1, b2, b3 = B
    m = pmul
    return (
        lin([(1, m(a0, b0)), (-1, m(a1, b1)), (-1, m(a2, b2)), (-1, m(a3, b3))]),
        lin([(1, m(a0, b1)), (1, m(a1, b0)), (1, m(a2, b3)), (-1, m(a3, b2))]),
        lin([(1, m(a0, b2)), (-1, m(a1, b3)), (1, m(a2, b0)), (1, m(a3, b1))]),
        lin([(1, m(a0, b3)), (1, m(a1, b2)), (-1, m(a2, b1)), (1, m(a3, b0))]),
    )


def qconj(A):  # inverse of a unit quaternion
    return (A[0], pneg(A[1]), pneg(A[2]), pneg(A[3]))


def two_re(A):
    return {k: 2 * v for k, v in A[0].items()}


def chunk_of(key, a):
    return (key >> (CHUNK * a)) & CHUNK_MASK


def decode_chunk(ch):
    return tuple((ch >> (BITS * c)) & NIB for c in range(4))


def quat_degree(key, a):
    return sum(decode_chunk(chunk_of(key, a)))


# ---------------------------------------------------------------------------
# Analytic Haar moments on S^3
#   E[w^{2a0} x^{2a1} y^{2a2} z^{2a3}] = prod (1/2)_{a_j} / (2)_{sum a_j}
#   any odd exponent -> 0
# ---------------------------------------------------------------------------
_poch_cache = {}


def poch(x, n):
    key = (x, n)
    r = _poch_cache.get(key)
    if r is None:
        r = Fraction(1)
        for t in range(n):
            r *= x + t
        _poch_cache[key] = r
    return r


_haar_cache = {}


def haar(e):
    r = _haar_cache.get(e)
    if r is not None:
        return r
    if any(x & 1 for x in e):
        r = Fraction(0)
    else:
        half = [x // 2 for x in e]
        num = Fraction(1)
        for h in half:
            num *= poch(Fraction(1, 2), h)
        r = num / poch(Fraction(2), sum(half))
    _haar_cache[e] = r
    return r


def weighted_moment(e, beta):
    """E[ w^e0 x^e1 y^e2 z^e3 * (c + d w)^2 ],  c = 1 + beta/2, d = beta/2."""
    c = 1 + beta / 2
    d = beta / 2
    e1 = (e[0] + 1,) + e[1:]
    e2 = (e[0] + 2,) + e[1:]
    return c * c * haar(e) + 2 * c * d * haar(e1) + d * d * haar(e2)


def weighted_table(beta):
    """One-chord (single quaternion) weighted moments for all exponent
    patterns 0..MAXE, scaled to integers over a common denominator."""
    vals = {}
    for e in product(range(MAXE + 1), repeat=4):
        ch = 0
        for c in range(4):
            ch |= e[c] << (BITS * c)
        vals[ch] = weighted_moment(e, beta)
    D = 1
    for v in vals.values():
        D = lcm(D, v.denominator)
    table = {ch: v.numerator * (D // v.denominator) for ch, v in vals.items()}
    return table, D


def integrate(poly, table, D):
    tot = 0
    sh1 = CHUNK
    sh2 = 2 * CHUNK
    for k, coef in poly.items():
        m = table[k & CHUNK_MASK]
        if not m:
            continue
        m2 = table[(k >> sh1) & CHUNK_MASK]
        if not m2:
            continue
        m3 = table[(k >> sh2) & CHUNK_MASK]
        if not m3:
            continue
        tot += coef * m * m2 * m3
    return Fraction(tot, D ** NQ)


def integrate_direct_beta0(poly):
    tot = Fraction(0)
    for k, coef in poly.items():
        m = Fraction(1)
        for a in range(NQ):
            m *= haar(decode_chunk(chunk_of(k, a)))
            if not m:
                break
        tot += coef * m
    return tot


# ---------------------------------------------------------------------------
def fail(msg):
    sys.stderr.write("VERIFICATION FAILED: " + msg + "\n")
    sys.exit(1)


def main():
    Q = [tuple(var(a, c) for c in range(4)) for a in range(NQ)]
    Q1, Q2, Q3 = Q

    F = [
        {0: 1},                                                  # f0
        two_re(Q1),                                              # f1
        two_re(Q2),                                              # f2
        two_re(qmul(Q1, qconj(Q2))),                             # f3
        two_re(Q3),                                              # f4
        two_re(qmul(qconj(Q1), qconj(Q3))),                      # f5
        two_re(qmul(qconj(Q2), Q3)),                             # f6
        two_re(qmul(qmul(qconj(Q1), qconj(Q3)), Q2)),            # f7
    ]
    NF = len(F)

    # Degree check: each feature is at most linear in each quaternion, so a
    # product of four has degree <= 4 per quaternion, <= 6 with h^2.
    for idx, f in enumerate(F):
        for k in f:
            for a in range(NQ):
                if quat_degree(k, a) > 1:
                    fail("feature f%d not multilinear in q%d" % (idx, a + 1))

    # Sanity of moment formula: E[(|q|^2)^n] = 1
    norm2 = lin([(1, pmul(var(0, c), var(0, c))) for c in range(4)])
    p = {0: 1}
    for n in range(1, 4):
        p = pmul(p, norm2)
        if integrate_direct_beta0(p) != 1:
            fail("Haar normalization E[|q|^%d] != 1" % (2 * n))

    # Cached pairwise feature products
    P = {}
    for i in range(NF):
        for j in range(i, NF):
            P[(i, j)] = pmul(F[i], F[j])

    def pair(i, j):
        return P[(i, j)] if i <= j else P[(j, i)]

    quads = list(combinations_with_replacement(range(NF), 4))
    if len(quads) != 330:
        fail("expected 330 quadruples, got %d" % len(quads))

    betas = [Fraction(0), Fraction(1, 10), Fraction(1, 2)]
    tables = [weighted_table(b) for b in betas]

    results = {}
    for (i, j, k, l) in quads:
        poly = pmul(pair(i, j), pair(k, l))
        # Symmetry check: alternative pairings give the identical polynomial
        if pmul(pair(i, k), pair(j, l)) != poly or pmul(pair(i, l), pair(j, k)) != poly:
            fail("pairing symmetry for (%d,%d,%d,%d)" % (i, j, k, l))
        for bi, (table, D) in enumerate(tables):
            results[(bi, i, j, k, l)] = integrate(poly, table, D)

    # ------------------------------------------------------------------ checks
    if len(results) != 990:
        fail("expected 990 rows, got %d" % len(results))

    # Haar orthonormality at beta=0 (h == 1): moment(0,0,i,j) == delta_ij
    for i in range(NF):
        for j in range(i, NF):
            v = results[(0, 0, 0, i, j)]
            if v != (1 if i == j else 0):
                fail("Kronecker check (0,0,%d,%d) = %s" % (i, j, v))

    # Closed forms valid for every beta
    for bi, b in enumerate(betas):
        c = 1 + b / 2
        d = b / 2
        base = c * c + d * d / 4
        if results[(bi, 0, 0, 0, 0)] != base ** 3:
            fail("closed form (0,0,0,0) beta=%s" % b)
        if results[(bi, 0, 0, 0, 1)] != c * d * base ** 2:
            fail("closed form (0,0,0,1) beta=%s" % b)

    # Character-theory values at beta=0
    expected0 = {
        (1, 1, 1, 1): Fraction(2),
        (1, 1, 2, 2): Fraction(1),
        (1, 1, 1, 0): Fraction(0),
        (0, 1, 2, 3): Fraction(1, 2),
        (0, 1, 4, 5): Fraction(1, 2),
        (0, 2, 4, 6): Fraction(1, 2),
    }
    for q, val in expected0.items():
        sq = tuple(sorted(q))
        if results[(0,) + sq] != val:
            fail("character value %s at beta=0: got %s" % (sq, results[(0,) + sq]))

    # Positivity of diagonal fourfold moments and of h^2 f_i^2 f_j^2
    for bi in range(len(betas)):
        for i in range(NF):
            if results[(bi, i, i, i, i)] <= 0:
                fail("positivity (%d,%d,%d,%d) beta index %d" % (i, i, i, i, bi))
            for j in range(i, NF):
                if results[(bi, i, i, j, j)] <= 0:
                    fail("positivity (%d,%d,%d,%d) beta index %d" % (i, i, j, j, bi))

    # Permutation symmetry of lookup (sorted canonical keys)
    for (i, j, k, l) in quads:
        for bi in range(len(betas)):
            key = (bi,) + tuple(sorted((l, i, k, j)))
            if results[key] != results[(bi, i, j, k, l)]:
                fail("permutation symmetry")

    sys.stderr.write("All checks passed: 990 rows verified.\n")

    # ------------------------------------------------------------------ output
    out = ["beta,i,j,k,l,moment"]
    for bi, b in enumerate(betas):
        for (i, j, k, l) in quads:
            out.append("%s,%d,%d,%d,%d,%s" % (b, i, j, k, l, results[(bi, i, j, k, l)]))
    sys.stdout.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
