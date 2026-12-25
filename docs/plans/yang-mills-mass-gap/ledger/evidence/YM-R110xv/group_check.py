"""Usage: python3 group_check.py.  Exact check (integers) of the finite part of the group of Section 2 of the note, for 2 x 2 copies.
The space is C^(copies) x F_00 x F_01 x F_10 x F_11 with F_c = C^2 x C^2.  Every operator is a signed permutation matrix, stored as
(perm, sign): e_j -> sign[j] e_perm[j].  r1^c = s3 x 1 on F_c in every copy;  r2^c = s1 x 1 on F_c in copy c and 1 x s3 on F_c in the
other copies.  S, T move the copies and the factors F_c in the same way.  (The factors SU(2) and q_1..q_4 of the full group
commute with all r and only add further tensor factors.)"""
import itertools, sys
import numpy as np
C = [(a, b) for a in range(2) for b in range(2)]; K = len(C); n = 4**K
# basis vector: copy index c0, and for every factor two bits (x, z')
idx = {}; states = []
for c0 in range(K):
    for bits in itertools.product(range(4), repeat=K):
        idx[(c0,)+bits] = len(states); states.append((c0,)+bits)
N = len(states)
def op(f):
    p = np.empty(N, int); s = np.empty(N, int)
    for j, v in enumerate(states):
        w, sg = f(v); p[j] = idx[w]; s[j] = sg
    return p, s
def mul(A, B):                       # A after B
    return A[0][B[0]], A[1][B[0]]*B[1]
def inv(A):
    p = np.empty(N, int); s = np.empty(N, int); p[A[0]] = np.arange(N); s[A[0]] = A[1]; return p, s
def eq(A, B): return np.array_equal(A[0], B[0]) and np.array_equal(A[1], B[1])
def traces(A):                       # trace in every diagonal block (copy)
    d = np.where(A[0] == np.arange(N), A[1], 0); return [int(d[k*n:(k+1)*n].sum()) for k in range(K)]
def r1(c):
    k = C.index(c)
    return op(lambda v: (v, 1-2*(v[1+k] >> 1)))
def r2(c):
    k = C.index(c)
    def f(v):
        if v[0] == k:
            w = list(v); w[1+k] ^= 2; return tuple(w), 1
        return v, 1-2*(v[1+k] & 1)
    return op(f)
def shift(d):
    m = [C.index(((c[0]+d[0]) % 2, (c[1]+d[1]) % 2)) for c in C]
    def f(v):
        w = [0]*(K+1); w[0] = m[v[0]]
        for k in range(K): w[1+m[k]] = v[1+k]
        return tuple(w), 1
    return op(f)
one = op(lambda v: (v, 1))
S, T = shift((1, 0)), shift((0, 1))
R = {c: (r1(c), r2(c)) for c in C}
ok = {}
ok["S, T permute the pairs"] = all(eq(mul(mul(g, R[c][i]), inv(g)), R[((c[0]+d[0]) % 2, (c[1]+d[1]) % 2)][i])
                                  for g, d in ((S, (1, 0)), (T, (0, 1))) for c in C for i in (0, 1))
ok["squares are 1"] = all(eq(mul(R[c][i], R[c][i]), one) for c in C for i in (0, 1))
def comm(A, B): return mul(mul(A, B), mul(inv(A), inv(B)))
ok["commutator of the pair c: -1 on copy c, +1 on the others"] = all(
    traces(comm(*R[c])) == [(-n if k == C.index(c) else n) for k in range(K)] and np.array_equal(comm(*R[c])[0], np.arange(N)) for c in C)
ok["elements of different pairs commute"] = all(eq(comm(R[c][i], R[d][j]), one) for c in C for d in C if c != d for i in (0, 1) for j in (0, 1))
bad = 0; cnt = 0
for ex in itertools.product((0, 1), repeat=2*K):
    if not any(ex): continue
    M = one
    for k, c in enumerate(C):
        if ex[2*k]: M = mul(M, R[c][0])
        if ex[2*k+1]: M = mul(M, R[c][1])
    cnt += 1; bad += any(traces(M))
    for g in (S, T, mul(S, T)):
        cnt += 1; bad += any(traces(mul(g, M)))
ok["trace 0 in every copy for all %d nontrivial products, also times S, T, ST" % cnt] = bad == 0
for k, v in ok.items(): print(("holds   " if v else "FAILS   ")+k)
sys.exit(0 if all(ok.values()) else 1)
