#!/usr/bin/env python3
# Independent exact reducer (Opus) for the leading low-temperature Schur matrix
# of the six trap modes on the open Boolean 4-cube with Z2 links.
#
# Conventions (from the public registration only):
#   * vertices 0..15, bits 0..3; positive edge (v,i) goes from v along unset bit i to v|(1<<i)
#   * gauge tree: parent(v) = v with its highest set bit cleared (rooted at 0)
#   * canonical state: gauge so that every tree link is 0; state = 17 chord bits
#   * a plaquette is negative iff the xor of its four link bits is 1; defect = #negative plaquettes
#   * trap (i,j), i<j: link (u,i) negative iff bit j of u is 1, all other links positive; canonicalized
#   * block at vertex v: coset of the state under the span of the regauged toggles of the outgoing links of v
#   * P_v(0): uniform (1/m) over the m minimal-defect states of the coset
#   * H5 = restriction of sum_v (I - P_v(0)) to the defect-five states
#   * V[y,j] = #{v : y and trap j lie in the same v-coset}
#   * solve H5 X = V exactly; E = diag(column sums of V) - V^T X
#
# Registered predictions (saddle_states 288, incidence columns 18) are reported on stderr,
# not enforced. The eigenvalue structure checks requested by the registration are asserted.

import json
import sys
from fractions import Fraction

import numpy as np

NB = 4
NV = 1 << NB


def warn(msg):
    sys.stderr.write(msg + "\n")


# ---------------------------------------------------------------- lattice
EDGES = []  # list of (base vertex, direction)
EID = {}
for v in range(NV):
    for i in range(NB):
        if not (v >> i) & 1:
            EID[(v, i)] = len(EDGES)
            EDGES.append((v, i))
NE = len(EDGES)
assert NE == 32


def hibit(v):
    return v.bit_length() - 1


TREE = set()
for v in range(1, NV):
    h = hibit(v)
    TREE.add(EID[(v ^ (1 << h), h)])
assert len(TREE) == NV - 1
CHORDS = [e for e in range(NE) if e not in TREE]
NC = len(CHORDS)
assert NC == 17
NS = 1 << NC

PLAQ = []
for i in range(NB):
    for j in range(i + 1, NB):
        for v in range(NV):
            if (v >> i) & 1 or (v >> j) & 1:
                continue
            PLAQ.append((EID[(v, i)], EID[(v | (1 << j), i)],
                         EID[(v, j)], EID[(v | (1 << i), j)]))
assert len(PLAQ) == 24


def defect_mask(mask):
    return sum(((mask >> a) ^ (mask >> b) ^ (mask >> c) ^ (mask >> d)) & 1
               for a, b, c, d in PLAQ)


def gauge_vertex(mask, w):
    for i in range(NB):
        if (w >> i) & 1:
            mask ^= 1 << EID[(w ^ (1 << i), i)]
        else:
            mask ^= 1 << EID[(w, i)]
    return mask


def canon(mask):
    """Gauge tree links to zero; return the 17-bit chord state."""
    g = [0] * NV
    for v in range(1, NV):
        h = hibit(v)
        p = v ^ (1 << h)
        g[v] = g[p] ^ ((mask >> EID[(p, h)]) & 1)
    for e in TREE:
        u, i = EDGES[e]
        assert ((mask >> e) & 1) ^ g[u] ^ g[u | (1 << i)] == 0
    out = 0
    for k, e in enumerate(CHORDS):
        u, i = EDGES[e]
        bit = ((mask >> e) & 1) ^ g[u] ^ g[u | (1 << i)]
        out |= bit << k
    return out


# ---------------------------------------------------------------- all states
S = np.arange(NS, dtype=np.int64)
FULL = np.zeros(NS, dtype=np.int64)
for k, e in enumerate(CHORDS):
    FULL |= ((S >> k) & 1) << e

DEF = np.zeros(NS, dtype=np.int64)
for a, b, c, d in PLAQ:
    DEF += ((FULL >> a) ^ (FULL >> b) ^ (FULL >> c) ^ (FULL >> d)) & 1

# sanity: canon is the identity on canonical masks; scalar and vector defects agree
for s in range(0, NS, 37):
    m = int(FULL[s])
    assert canon(m) == s
    assert defect_mask(m) == int(DEF[s])

# sanity: gauge invariance of canon and defect; linearity of canon
rng = np.random.default_rng(20261219)
for _ in range(300):
    m = int(rng.integers(0, 1 << NE))
    m2 = m
    for w in range(NV):
        if rng.integers(0, 2):
            m2 = gauge_vertex(m2, w)
    assert canon(m) == canon(m2)
    assert defect_mask(m) == defect_mask(m2)
    assert int(DEF[canon(m)]) == defect_mask(m)
    n = int(rng.integers(0, 1 << NE))
    assert canon(m ^ n) == canon(m) ^ canon(n)

# ---------------------------------------------------------------- traps
PAIRS = [(i, j) for i in range(NB) for j in range(i + 1, NB)]
TRAPS = []
for (i, j) in PAIRS:
    mask = 0
    for e, (u, d) in enumerate(EDGES):
        if d == i and (u >> j) & 1:
            mask |= 1 << e
    t = canon(mask)
    assert defect_mask(mask) == 4 and int(DEF[t]) == 4, (i, j)
    TRAPS.append(t)
assert len(set(TRAPS)) == 6

# ---------------------------------------------------------------- vertex blocks
GEN = {v: [canon(1 << EID[(v, i)]) for i in range(NB) if not (v >> i) & 1]
       for v in range(NV)}


def xor_basis(gens):
    basis = {}
    for g in gens:
        x = g
        for p in sorted(basis, reverse=True):
            if (x >> p) & 1:
                x ^= basis[p]
        if x:
            p = x.bit_length() - 1
            for q in list(basis):
                if (basis[q] >> p) & 1:
                    basis[q] ^= x
            basis[p] = x
    return basis


def reps_basis(basis):
    R = S.copy()
    for p in sorted(basis, reverse=True):
        R ^= ((R >> p) & 1) * np.int64(basis[p])
    return R


def span_elems(gens):
    sp = {0}
    for g in gens:
        sp |= {x ^ g for x in sp}
    return sorted(sp)


def reps_min(sp):
    R = S.copy()
    for s in sp:
        R = np.minimum(R, S ^ np.int64(s))
    return R


REP = {}
MIND = {}
MCOUNT = {}
for v in range(NV):
    basis = xor_basis(GEN[v])
    sp = span_elems(GEN[v])
    assert len(sp) == 1 << len(basis)
    R1 = reps_basis(basis)
    R2 = reps_min(sp)
    # R1 representative lies in the coset
    assert np.all(np.isin(S ^ R1, np.array(sp, dtype=np.int64)))
    # the two algorithms induce the same partition
    n1 = len(np.unique(R1))
    n2 = len(np.unique(R2))
    n12 = len(np.unique(R1 * NS + R2))
    assert n1 == n2 == n12 == NS // len(sp), (v, n1, n2, n12)
    REP[v] = R1
    mind = np.full(NS, 10 ** 6, dtype=np.int64)
    np.minimum.at(mind, R1, DEF)
    ismin = (DEF == mind[R1]).astype(np.int64)
    MIND[v] = mind
    MCOUNT[v] = np.bincount(R1, weights=ismin, minlength=NS).astype(np.int64)

# ---------------------------------------------------------------- saddle states
D5 = [int(s) for s in np.nonzero(DEF == 5)[0]]
N5 = len(D5)
IDX = {s: k for k, s in enumerate(D5)}
if N5 != 288:
    warn("PREDICTION MISMATCH: saddle_states = %d (expected 288)" % N5)

H = [dict() for _ in range(N5)]
V = [[0] * 6 for _ in range(N5)]

for v in range(NV):
    R = REP[v]
    groups = {}
    for k, s in enumerate(D5):
        groups.setdefault(int(R[s]), []).append(k)
    for k in range(N5):
        H[k][k] = H[k].get(k, Fraction(0)) + 1
    for r, mem in groups.items():
        if int(MIND[v][r]) == 5:
            m = int(MCOUNT[v][r])
            assert m == len(mem), (v, r, m, len(mem))
            w = Fraction(1, m)
            for a in mem:
                for b in mem:
                    H[a][b] = H[a].get(b, Fraction(0)) - w
    trep = [int(R[t]) for t in TRAPS]
    for k, s in enumerate(D5):
        rs = int(R[s])
        for j in range(6):
            if rs == trep[j]:
                V[k][j] += 1

for k in range(N5):
    H[k] = {b: x for b, x in H[k].items() if x != 0}
    assert H[k].get(k, 0) > 0
    for b, x in H[k].items():
        assert H[b].get(k, 0) == x  # exact symmetry

# ---------------------------------------------------------------- components
seen = [False] * N5
COMPS = []
for k0 in range(N5):
    if seen[k0]:
        continue
    seen[k0] = True
    comp = [k0]
    stack = [k0]
    while stack:
        a = stack.pop()
        for b in H[a]:
            if b != a and not seen[b]:
                seen[b] = True
                comp.append(b)
                stack.append(b)
    COMPS.append(sorted(comp))
BLOCK_SIZES = sorted(len(c) for c in COMPS)


def gauss_solve(A, B):
    n = len(A)
    w = len(B[0])
    M = [list(A[r]) + list(B[r]) for r in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            raise ArithmeticError("singular H5 block")
        M[col], M[piv] = M[piv], M[col]
        inv = 1 / M[col][col]
        pr = [x * inv for x in M[col]]
        M[col] = pr
        nz = [k for k in range(col, n + w) if pr[k] != 0]
        for r in range(n):
            if r == col:
                continue
            f = M[r][col]
            if f != 0:
                row = M[r]
                for k in nz:
                    row[k] -= f * pr[k]
    return [M[r][n:] for r in range(n)]


X = [[Fraction(0)] * 6 for _ in range(N5)]
for comp in COMPS:
    pos = {a: t for t, a in enumerate(comp)}
    A = [[Fraction(0)] * len(comp) for _ in comp]
    for a in comp:
        for b, x in H[a].items():
            assert b in pos
            A[pos[a]][pos[b]] = x
    B = [[Fraction(V[a][j]) for j in range(6)] for a in comp]
    if all(x == 0 for row in B for x in row):
        continue
    sol = gauss_solve(A, B)
    for a in comp:
        X[a] = sol[pos[a]]

# exact residual and positivity
for a in range(N5):
    for j in range(6):
        acc = Fraction(0)
        for b, x in H[a].items():
            acc += x * X[b][j]
        assert acc == V[a][j], ("residual", a, j)
        assert X[a][j] >= 0, ("positivity", a, j)

# ---------------------------------------------------------------- Schur matrix
COLSUM = [sum(V[a][j] for a in range(N5)) for j in range(6)]
SUPPORT = [sum(1 for a in range(N5) if V[a][j] != 0) for j in range(6)]
warn("incidence column sums: %s ; column supports: %s" % (COLSUM, SUPPORT))
if any(c != 18 for c in COLSUM):
    warn("PREDICTION MISMATCH: incidence column sums %s (expected 18)" % COLSUM)

E = [[Fraction(0)] * 6 for _ in range(6)]
for j in range(6):
    for k in range(6):
        acc = Fraction(COLSUM[j]) if j == k else Fraction(0)
        for a in range(N5):
            if V[a][j]:
                acc -= V[a][j] * X[a][k]
        E[j][k] = acc

for j in range(6):
    for k in range(6):
        assert E[j][k] == E[k][j], ("E symmetry", j, k)


def share(p, q):
    return len(set(p) & set(q))


a_ = E[0][0]
b_ = None
c_ = None
for j in range(6):
    for k in range(6):
        s = share(PAIRS[j], PAIRS[k])
        if s == 2:
            assert E[j][k] == a_
        elif s == 1:
            if b_ is None:
                b_ = E[j][k]
            assert E[j][k] == b_
        else:
            if c_ is None:
                c_ = E[j][k]
            assert E[j][k] == c_

EIGS = [a_ + 4 * b_ + c_, a_ - c_, a_ - 2 * b_ + c_]


def matvec(M, w):
    return [sum(M[j][k] * w[k] for k in range(6)) for j in range(6)]


# exact eigenvector checks
ones = [Fraction(1)] * 6
assert matvec(E, ones) == [EIGS[0] * x for x in ones]
for el in range(NB):
    w = [Fraction(2 * (1 if el in p else 0) - 1) for p in PAIRS]
    assert matvec(E, w) == [EIGS[1] * x for x in w]
for (p1, p2) in [(((0, 1), (2, 3)), ((0, 2), (1, 3))),
                 (((0, 1), (2, 3)), ((0, 3), (1, 2)))]:
    w = [Fraction(1 if p in p1 else (-1 if p in p2 else 0)) for p in PAIRS]
    assert matvec(E, w) == [EIGS[2] * x for x in w]

# float cross-check with multiplicities
fl = np.linalg.eigvalsh(np.array([[float(x) for x in row] for row in E]))
expect = sorted([float(EIGS[0])] + [float(EIGS[1])] * 3 + [float(EIGS[2])] * 2)
assert np.allclose(sorted(fl), expect, rtol=1e-12, atol=1e-12)

assert min(EIGS) > 0, ("smallest eigenvalue not positive", EIGS)
assert EIGS[0] == min(EIGS), ("a+4b+c is not the minimum", EIGS)


def frac(x):
    x = Fraction(x)
    return [x.numerator, x.denominator]


print(json.dumps({
    "incidence": [int(c) for c in COLSUM],
    "saddle_states": N5,
    "block_sizes": BLOCK_SIZES,
    "matrix": [[frac(x) for x in row] for row in E],
    "eigenvalues": [frac(x) for x in EIGS],
}))
