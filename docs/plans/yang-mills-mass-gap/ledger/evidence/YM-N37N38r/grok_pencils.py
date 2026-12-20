#!/usr/bin/env python3
"""Exact finite-feature reversible kernel checks. Python 3, rationals only."""

import csv
import sys
from fractions import Fraction
from itertools import product


LENGTHS = (0, 4, 4, 6, 4, 6, 6, 6)
NFEAT = 8
Q0 = Fraction(1, 2)
ETA = Fraction(1, 50)
P_VALUES = (9, 18)
ORDERS = (1, 2)
TAYLOR_MAX = 400


def F(x):
    return x if isinstance(x, Fraction) else Fraction(x)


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
    return (q[0], -q[1], -q[2], -q[3])


def features(qs):
    q1, q2, q3 = qs
    q1i, q2i, q3i = qconj(q1), qconj(q2), qconj(q3)
    return [
        Fraction(1),
        2 * q1[0],
        2 * q2[0],
        2 * qmul(q1, q2i)[0],
        2 * q3[0],
        2 * qmul(q1i, q3i)[0],
        2 * qmul(q2i, q3)[0],
        2 * qmul(qmul(q1i, q3i), q2)[0],
    ]


def h_weight(beta, qs):
    h = Fraction(1)
    half = beta / 2
    for q in qs:
        h *= 1 + half * (1 + q[0])
    return h


def pins():
    out = []
    for s1, s2, s3 in product((1, -1), repeat=3):
        qs = (
            (F(s1), F(0), F(0), F(0)),
            (F(s2), F(0), F(0), F(0)),
            (F(s3), F(0), F(0), F(0)),
        )
        label = "".join("+" if s > 0 else "-" for s in (s1, s2, s3))
        out.append((label, qs))
    generic = (
        (F(1) / 2, F(1) / 2, F(1) / 2, F(1) / 2),
        (F(3) / 5, F(4) / 5, F(0), F(0)),
        (F(0), F(1) / 3, F(2) / 3, F(2) / 3),
    )
    out.append(("generic", generic))
    return out


def zeros(n=NFEAT, m=None):
    if m is None:
        m = n
    return [[Fraction(0) for _ in range(m)] for _ in range(n)]


def eye_like_diag(diag):
    n = len(diag)
    A = zeros(n)
    for i, v in enumerate(diag):
        A[i][i] = v
    return A


def matmul(A, B):
    n = len(A)
    m = len(B[0])
    kdim = len(B)
    C = zeros(n, m)
    for i in range(n):
        Ai = A[i]
        Ci = C[i]
        for k in range(kdim):
            aik = Ai[k]
            if aik == 0:
                continue
            Bk = B[k]
            for j in range(m):
                Ci[j] += aik * Bk[j]
    return C


def matvec(A, v):
    n = len(A)
    out = [Fraction(0) for _ in range(n)]
    for i in range(n):
        s = Fraction(0)
        Ai = A[i]
        for j in range(len(v)):
            s += Ai[j] * v[j]
        out[i] = s
    return out


def dot(u, v):
    s = Fraction(0)
    for a, b in zip(u, v):
        s += a * b
    return s


def vec_eq(u, v):
    return all(a == b for a, b in zip(u, v))


def mat_scale(A, c):
    return [[c * x for x in row] for row in A]


def mat_add(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_sub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def transpose(A):
    return [[A[j][i] for j in range(len(A))] for i in range(len(A[0]))]


def apow(a, L):
    if L == 0:
        return Fraction(1)
    return a ** L


def load_moments(path):
    by_beta = {}
    with open(path, newline="") as fh:
        reader = csv.reader(fh)
        for row in reader:
            if not row or all(not c.strip() for c in row):
                continue
            cells = [c.strip() for c in row]
            if cells[0].lower() in ("beta", "b"):
                continue
            try:
                beta = Fraction(cells[0])
            except (ValueError, ZeroDivisionError):
                continue
            i, j, k, l = (int(cells[1]), int(cells[2]), int(cells[3]), int(cells[4]))
            mom = Fraction(cells[5])
            key = tuple(sorted((i, j, k, l)))
            by_beta.setdefault(beta, {})[key] = mom
    tensors = {}
    for beta, stored in by_beta.items():
        M = [[[[Fraction(0) for _ in range(NFEAT)] for _ in range(NFEAT)]
              for _ in range(NFEAT)] for _ in range(NFEAT)]
        for (a, b, c, d), mom in stored.items():
            idxs = (a, b, c, d)
            seen = set()
            # fill every permutation of the sorted key
            from itertools import permutations as perms
            for p in perms(idxs):
                if p in seen:
                    continue
                seen.add(p)
                M[p[0]][p[1]][p[2]][p[3]] = mom
        tensors[beta] = M
    return tensors


def gram_S(M):
    S = zeros()
    for i in range(NFEAT):
        for j in range(NFEAT):
            S[i][j] = M[0][0][i][j]
    return S


def transfer_ops(beta, S):
    a = beta / (4 * (1 + beta))
    Cdiag = [apow(a, L) for L in LENGTHS]
    C = eye_like_diag(Cdiag)
    SC = matmul(S, C)
    powers = {0: eye_like_diag([Fraction(1)] * NFEAT), 1: SC}
    A = {1: C}
    return C, SC, powers, A


def ensure_power(powers, SC, k):
    if k in powers:
        return powers[k]
    # binary-style fill sequentially
    last = max(powers)
    cur = powers[last]
    for t in range(last + 1, k + 1):
        cur = matmul(cur, SC)
        powers[t] = cur
    return powers[k]


def A_of(l, C, SC, powers, A):
    if l in A:
        return A[l]
    Pwr = ensure_power(powers, SC, l - 1)
    A[l] = matmul(C, Pwr)
    return A[l]


def moment_contract_linear(M, u):
    """T_ab = int h^2 f_a f_b (u·f) = sum_i u_i M[a][b][i][0]."""
    T = zeros()
    for a in range(NFEAT):
        for b in range(NFEAT):
            s = Fraction(0)
            for i in range(NFEAT):
                if u[i] != 0:
                    s += u[i] * M[a][b][i][0]
            T[a][b] = s
    return T


def moment_contract_bilinear(M, u, d):
    """T_ab = int h^2 f_a f_b (u·f)(d·f) = sum_{i,j} u_i d_j M[a][b][i][j]."""
    T = zeros()
    for a in range(NFEAT):
        for b in range(NFEAT):
            s = Fraction(0)
            Mab = M[a][b]
            for i in range(NFEAT):
                ui = u[i]
                if ui == 0:
                    continue
                row = Mab[i]
                for j in range(NFEAT):
                    dj = d[j]
                    if dj != 0:
                        s += ui * dj * row[j]
            T[a][b] = s
    return T


def denom_info(d):
    d0 = d[0]
    radius = Fraction(0)
    for i in range(1, NFEAT):
        radius += 2 * abs(d[i])
    if d0 <= radius:
        return None
    eps = radius / d0
    return d0, radius, eps


def apply_p_integral(M, u, d, order, info):
    d0, _radius, _eps = info
    lin = moment_contract_linear(M, u)
    if order == 1:
        return mat_scale(lin, Fraction(1) / d0)
    bil = moment_contract_bilinear(M, u, d)
    # (2 d0 * lin - bil) / d0^2
    num = mat_sub(mat_scale(lin, 2 * d0), bil)
    return mat_scale(num, Fraction(1) / (d0 * d0))


def is_positive_definite(A):
    n = len(A)
    M = [row[:] for row in A]
    for k in range(n):
        pivot = M[k][k]
        if pivot <= 0:
            return False
        for i in range(k + 1, n):
            Mik = M[i][k]
            if Mik == 0:
                continue
            factor = Mik / pivot
            for j in range(k + 1, n):
                M[i][j] -= factor * M[k][j]
        for i in range(k + 1, n):
            for j in range(i + 1, n):
                M[j][i] = M[i][j]
    return True


def ceil_12(x):
    if x < 0:
        raise ValueError("delta must be nonnegative")
    scale = 10 ** 12
    scaled = x * scale
    q, r = divmod(scaled.numerator, scaled.denominator)
    if r:
        q += 1
    whole, frac = divmod(q, scale)
    return f"{whole}.{frac:012d}"


def exp_decision(beta, P):
    """Decide exp(24 beta P) ?<= R with rational Taylor bounds."""
    x = 24 * beta * P
    R = (Fraction(21, 20) ** 2) * (((1 + 2 * beta) ** 9) * ((1 + beta) ** 6)) ** P
    if x == 0:
        return "PASS" if Fraction(1) <= R else "FAIL"
    term = Fraction(1)
    partial = Fraction(1)
    for N in range(1, TAYLOR_MAX + 1):
        term = term * x / N
        partial += term
        lower = partial
        if lower >= R:
            return "FAIL"
        next_term = term * x / (N + 1)
        if x < (N + 2):
            upper = partial + next_term / (1 - x / (N + 2))
            if upper <= R:
                return "PASS"
    return "UNRESOLVED"


def constant_identities(S, A, c, P, t, Z):
    if Z == 0:
        return False
    m = matvec(S, c[P - t])
    m = [x / Z for x in m]
    if dot(m, c[t]) != 1:
        return False
    for j in (1, 2):
        left = matvec(A[j], m)
        right = [x / Z for x in c[P - t + j]]
        if not vec_eq(left, right):
            return False
        left2 = matvec(A[j], matvec(S, c[t - j]))
        if not vec_eq(left2, c[t]):
            return False
    return True


def fmt_beta(beta):
    return str(beta)


def main():
    if len(sys.argv) < 2:
        sys.stderr.write("usage: python3 kernel.py INPUT.csv\n")
        sys.exit(2)
    tensors = load_moments(sys.argv[1])
    pin_list = pins()
    betas = sorted(tensors)
    rows_out = []
    for beta in betas:
        M = tensors[beta]
        S = gram_S(M)
        C, SC, powers, A = transfer_ops(beta, S)
        max_l = max(P_VALUES)
        for l in range(1, max_l + 1):
            A_of(l, C, SC, powers, A)
        h_cache = {}
        for P in P_VALUES:
            t = P // 3
            H = exp_decision(beta, P)
            for label, qs in pin_list:
                fv = features(qs)
                hb = h_weight(beta, qs)
                c = {}
                needed = {P, t, P - t, t - 1, t - 2, P - t + 1, P - t + 2}
                for l in needed:
                    c[l] = [hb * x for x in matvec(A[l], fv)]
                Z = hb * dot(fv, c[P])
                const_ok = constant_identities(S, A, c, P, t, Z)
                const_s = "PASS" if const_ok else "fail"
                info_G = denom_info(c[t])
                info_1 = denom_info(c[P - t + 1])
                info_2 = denom_info(c[P - t + 2])
                for order in ORDERS:
                    dG = d1 = d2 = ""
                    pencil = "UNRESOLVED"
                    if info_G is not None:
                        dG = ceil_12(info_G[2] ** order)
                    if info_1 is not None:
                        d1 = ceil_12(info_1[2] ** order)
                    if info_2 is not None:
                        d2 = ceil_12(info_2[2] ** order)
                    if (
                        info_G is not None
                        and info_1 is not None
                        and info_2 is not None
                        and Z != 0
                    ):
                        Graw = apply_p_integral(M, c[P - t], c[t], order, info_G)
                        G = mat_scale(Graw, Fraction(1) / Z)
                        J1 = apply_p_integral(M, c[t - 1], c[P - t + 1], order, info_1)
                        J2 = apply_p_integral(M, c[t - 2], c[P - t + 2], order, info_2)
                        B1 = mat_scale(matmul(A[1], matmul(J1, A[1])), Z)
                        B2 = mat_scale(matmul(A[2], matmul(J2, A[2])), Z)
                        deltaG = info_G[2] ** order
                        delta1 = info_1[2] ** order
                        delta2 = info_2[2] ** order
                        B = mat_sub(
                            mat_scale(B1, (1 + Q0) / (1 - delta1)),
                            mat_scale(B2, Fraction(1) / (1 + delta2)),
                        )
                        G_pd = is_positive_definite(G)
                        GBG = matmul(G, matmul(B, G))
                        pencil_mat = mat_sub(
                            mat_scale(G, (Q0 + ETA) * (1 - deltaG)),
                            GBG,
                        )
                        if G_pd and is_positive_definite(pencil_mat):
                            pencil = "PASS"
                    rows_out.append(
                        ",".join(
                            [
                                fmt_beta(beta),
                                str(P),
                                label,
                                str(order),
                                dG,
                                d1,
                                d2,
                                const_s,
                                pencil,
                                H,
                            ]
                        )
                    )
    sys.stdout.write(
        "beta,P,pin,order,deltaG_upper,delta1_upper,delta2_upper,constant,pencil,H_budget\n"
    )
    sys.stdout.write("\n".join(rows_out) + "\n")


if __name__ == "__main__":
    main()
