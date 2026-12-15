from fractions import Fraction
import sys

NLEG = 6
DIM = 1 << NLEG
DEN = 192


def bit(n, i):
    return (n >> i) & 1


def eps(a, b):
    if a == b:
        return 0
    return 1 if (a, b) == (0, 1) else -1


def pairings(legs):
    if not legs:
        yield []
        return
    first = legs[0]
    for k in range(1, len(legs), 2):
        for p in pairings(legs[1:k]):
            for q in pairings(legs[k + 1:]):
                yield [(first, legs[k])] + p + q


def matmul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    C = [[Fraction(0)] * p for _ in range(n)]
    for i in range(n):
        Ai, Ci = A[i], C[i]
        for k in range(m):
            a = Ai[k]
            if a == 0:
                continue
            Bk = B[k]
            for j in range(p):
                if Bk[j] != 0:
                    Ci[j] += a * Bk[j]
    return C


def transpose(A):
    return [list(r) for r in zip(*A)]


def inverse(G):
    n = len(G)
    M = [list(G[i]) + [Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    for c in range(n):
        piv = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[piv] = M[piv], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [row[n:] for row in M]


def rank(A):
    M = [list(r) for r in A]
    rk, rows, cols = 0, len(M), len(M[0])
    for c in range(cols):
        piv = next((r for r in range(rk, rows) if M[r][c] != 0), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        for r in range(rk + 1, rows):
            if M[r][c] != 0:
                f = M[r][c] / M[rk][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[rk])]
        rk += 1
    return rk


def kron_conj(P, mats):
    nl = len(mats)
    d = 1 << nl
    K = [[Fraction(1)] * d for _ in range(d)]
    for r in range(d):
        for c in range(d):
            v = 1
            for i in range(nl):
                v *= mats[i][bit(r, i)][bit(c, i)]
            K[r][c] = Fraction(v)
    return matmul(matmul(K, P), transpose(K))


def check_projector(P, name):
    n = len(P)
    assert all(P[r][c] == P[c][r] for r in range(n) for c in range(n)), name + " not Hermitian"
    assert matmul(P, P) == P, name + " not idempotent"
    assert rank(P) == 5, name + " rank != 5"
    assert sum(P[i][i] for i in range(n)) == 5, name + " trace != 5"


def main():
    pis = list(pairings(list(range(NLEG))))
    assert len(pis) == 5
    V = [[Fraction(1)] * len(pis) for _ in range(DIM)]
    for n in range(DIM):
        for j, pi in enumerate(pis):
            v = 1
            for a, b in pi:
                v *= eps(bit(n, a), bit(n, b))
            V[n][j] = Fraction(v)
    VT = transpose(V)
    G = matmul(VT, V)
    assert rank(G) == 5
    P0 = matmul(matmul(V, inverse(G)), VT)
    check_projector(P0, "mode0")

    I2 = [[1, 0], [0, 1]]
    J = [[0, 1], [-1, 0]]
    P1 = kron_conj(P0, [I2] * 3 + [J] * 3)
    check_projector(P1, "mode1")
    Pmut = kron_conj(P0, [I2] * 4 + [J] * 2)
    assert Pmut != P1, "parity mutation not rejected"

    # five defining factors: center -I acts as (-1)^5, so the invariant space is zero
    P2 = [[Fraction(0)] * 32 for _ in range(32)]

    out = []
    for mode, P in ((0, P0), (1, P1), (2, P2)):
        n = len(P)
        for r in range(n):
            for c in range(n):
                x = P[r][c] * DEN
                assert x.denominator == 1, "entry not over denominator 192"
                out.append("%d,%d,%d,%d,0" % (mode, r, c, x.numerator))
    sys.stdout.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
