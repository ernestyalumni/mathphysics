#!/usr/bin/env python3
from fractions import Fraction as Fr
import hashlib
import sys

C = [{0, 1, 3, 4}, {0, 2, 5, 6}, {1, 2, 7, 8}]
NE = 9
N = 8
CM = [sum(1 << e for e in c) for c in C]
PARAMS = [(Fr(1), Fr(1)), (Fr(3, 4), Fr(9, 16)), (Fr(1, 2), Fr(1, 4)),
          (Fr(1, 4), Fr(1, 16)), (Fr(1), Fr(1, 4)), (Fr(1), Fr(1, 16))]
PERIODS = [9, 18]
Q = Fr(1, 2)


def pop(n):
    return bin(n).count("1")


def edgemask(S):
    m = 0
    for i in range(3):
        if (S >> i) & 1:
            m ^= CM[i]
    return m


def fpow(a, e):
    return Fr(1) if e == 0 else a ** e


def kernel(z):
    a = (1 - z) / (1 + z)
    coef = [fpow(a, pop(edgemask(S))) for S in range(N)]
    D = [[sum((coef[S] if pop(S & (x ^ y)) % 2 == 0 else -coef[S])
              for S in range(N)) / 8 for y in range(N)] for x in range(N)]
    for x in range(N):
        assert sum(D[x]) == 1, "D not normalized"
        for y in range(N):
            assert D[x][y] == D[y][x], "D not symmetric"
    return D


def transfer(w, z):
    D = kernel(z)
    T = [[fpow(w, pop(x)) * D[x][y] * fpow(w, pop(y)) for y in range(N)]
         for x in range(N)]
    for x in range(N):
        for y in range(N):
            assert T[x][y] == T[y][x], "T not symmetric"
    return T


def matmul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum(A[i][k] * B[k][j] for k in range(m)) for j in range(p)]
            for i in range(n)]


def identity(n):
    return [[Fr(1) if i == j else Fr(0) for j in range(n)] for i in range(n)]


def powers(T, kmax):
    out = [identity(N)]
    for _ in range(kmax):
        out.append(matmul(out[-1], T))
    return out


def trace(A):
    return sum(A[i][i] for i in range(len(A)))


def is_psd(M):
    M = [row[:] for row in M]
    n = len(M)
    for i in range(n):
        for j in range(n):
            assert M[i][j] == M[j][i], "PSD target not symmetric"
    while M:
        n = len(M)
        if any(M[i][i] < 0 for i in range(n)):
            return False
        zi = next((i for i in range(n) if M[i][i] == 0), None)
        if zi is not None:
            if any(M[zi][j] != 0 for j in range(n)):
                return False
            M = [[M[i][j] for j in range(n) if j != zi]
                 for i in range(n) if i != zi]
            continue
        k = 0
        p = M[k][k]
        rest = [i for i in range(n) if i != k]
        M = [[M[i][j] - M[i][k] * M[k][j] / p for j in rest] for i in rest]
    return True


def compute(pw, P, b):
    t = P // 3
    F = [pw[t][b][y] for y in range(N)]
    R = [pw[P - t][y][b] for y in range(N)]
    Zb = pw[P][b][b]
    assert Zb > 0, "Z_b not positive"
    for y in range(N):
        assert F[y] > 0, "F not positive"
        assert R[y] > 0, "R not positive"
    nu = [F[y] * R[y] / Zb for y in range(N)]
    assert sum(nu) == 1, "nu not normalized"
    for y in range(N):
        assert nu[y] > 0, "marginal not positive"

    Ks = []
    for j in (1, 2):
        A = [pw[t - j][b][x] for x in range(N)]
        H = [pw[P - t + j][x][b] for x in range(N)]
        Tj = pw[j]
        for x in range(N):
            assert H[x] > 0, "H not positive"
        K = [[None] * N for _ in range(N)]
        for y in range(N):
            for yp in range(N):
                s = sum(A[x] * Tj[x][y] * Tj[x][yp] / H[x] for x in range(N))
                K[y][yp] = nu[yp] * Zb / (F[y] * F[yp]) * s
        for y in range(N):
            assert sum(K[y]) == 1, "K row not normalized"
            for yp in range(N):
                assert nu[y] * K[y][yp] == nu[yp] * K[yp][y], "not reversible"
        Ks.append(K)
    K1, K2 = Ks

    m = [Fr(0), Fr(0)]
    for y in range(N):
        m[y & 1] += nu[y]
    assert m[0] > 0 and m[1] > 0, "tag marginal not positive"
    tagKs = []
    for K in Ks:
        J = [[Fr(0), Fr(0)], [Fr(0), Fr(0)]]
        for y in range(N):
            for yp in range(N):
                J[y & 1][yp & 1] += nu[y] * K[y][yp]
        assert J[0][1] == J[1][0], "tag joint not symmetric"
        tK = [[J[a][c] / m[a] for c in range(2)] for a in range(2)]
        for a in range(2):
            assert sum(tK[a]) == 1, "tag K row not normalized"
        tagKs.append(tK)
    tK1, tK2 = tagKs

    vals = list(nu)
    for M in (K1, K2, tK1, tK2):
        for row in M:
            vals.extend(row)
    h = hashlib.sha256(",".join(str(v) for v in vals).encode("ascii")).hexdigest()

    T1 = trace(K1)
    T2 = trace(K2)
    T12 = trace(matmul(K1, K2))
    tagT1 = trace(tK1)
    tagT2 = trace(tK2)
    tail = T1 - tagT1

    G = [[nu[y] * ((Q if y == yp else Fr(0)) - (1 + Q) * K1[y][yp] + K2[y][yp])
          for yp in range(N)] for y in range(N)]
    sign = "pass" if is_psd(G) else "fail"
    return h, T1, T2, T12, tagT1, tagT2, tail, sign


def main():
    out = sys.stdout
    out.write("w,z,period,b,hash,T1,T2,T12,tagT1,tagT2,tail,sign\n")
    rows = 0
    for w, z in PARAMS:
        T = transfer(w, z)
        for P in PERIODS:
            pw = powers(T, P + 2)
            for b in range(N):
                h, T1, T2, T12, tT1, tT2, tail, sign = compute(pw, P, b)
                out.write(",".join([str(w), str(z), str(P), str(b), h,
                                    str(T1), str(T2), str(T12), str(tT1),
                                    str(tT2), str(tail), sign]) + "\n")
                rows += 1
    assert rows == 96


if __name__ == "__main__":
    main()
