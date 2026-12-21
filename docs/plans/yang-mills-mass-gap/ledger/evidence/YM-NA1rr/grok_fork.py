#!/usr/bin/env python3
"""Exact finite-state moments V, D_t, L_t, U_t with fractions.Fraction."""

from fractions import Fraction
import json


def F(x):
    return x if isinstance(x, Fraction) else Fraction(x)


def zeros(n):
    return [[Fraction(0) for _ in range(n)] for _ in range(n)]


def eye(n):
    m = zeros(n)
    for i in range(n):
        m[i][i] = Fraction(1)
    return m


def matmul(a, b):
    n, k, m = len(a), len(b), len(b[0])
    out = zeros(n) if m == len(a[0]) else [[Fraction(0) for _ in range(m)] for _ in range(n)]
    # rebuild with correct shape
    out = [[Fraction(0) for _ in range(m)] for _ in range(n)]
    for i in range(n):
        for j in range(m):
            s = Fraction(0)
            for t in range(k):
                s += a[i][t] * b[t][j]
            out[i][j] = s
    return out


def matpow(k, t):
    n = len(k)
    result = eye(n)
    base = [row[:] for row in k]
    e = t
    while e:
        if e & 1:
            result = matmul(result, base)
        base = matmul(base, base)
        e >>= 1
    return result


def matvec(k, v):
    n = len(k)
    out = [Fraction(0) for _ in range(n)]
    for i in range(n):
        s = Fraction(0)
        for j in range(n):
            s += k[i][j] * v[j]
        out[i] = s
    return out


def row_stationary(pi, k):
    n = len(pi)
    for j in range(n):
        s = Fraction(0)
        for i in range(n):
            s += pi[i] * k[i][j]
        if s != pi[j]:
            return False
    return True


def moments_sums(pi, k, f, t, start):
    """Direct finite sums over states."""
    n = len(pi)
    kt = matpow(k, t)
    mean = sum(pi[x] * f[x] for x in range(n))
    second = sum(pi[x] * f[x] * f[x] for x in range(n))
    v = second - mean * mean

    d = Fraction(0)
    for x in range(n):
        for y in range(n):
            diff = f[x] - f[y]
            d += pi[x] * kt[x][y] * diff * diff
    d /= 2

    ell = Fraction(0)
    for x in range(n):
        for y1 in range(n):
            for y2 in range(n):
                diff = f[y1] - f[y2]
                ell += pi[x] * kt[x][y1] * kt[x][y2] * diff * diff
    ell /= 2

    u = Fraction(0)
    for x in range(n):
        for g1 in range(n):
            for g2 in range(n):
                u += (
                    pi[x]
                    * kt[start][g1]
                    * kt[start][g2]
                    * (f[x] - f[g1])
                    * (f[x] - f[g2])
                )
    return v, d, ell, u


def moments_matrix(pi, k, f, t, start):
    """Independent exact matrix moments."""
    n = len(pi)
    kt = matpow(k, t)
    mean = sum(pi[x] * f[x] for x in range(n))
    second = sum(pi[x] * f[x] * f[x] for x in range(n))
    v = second - mean * mean

    f2 = [fx * fx for fx in f]
    m1 = matvec(kt, f)
    m2 = matvec(kt, f2)

    # D = (1/2) E[(f(X)-f(Y))^2]
    e_fx2 = second
    e_fy2 = sum(pi[x] * m2[x] for x in range(n))
    e_fxfy = sum(pi[x] * f[x] * m1[x] for x in range(n))
    d = (e_fx2 + e_fy2 - 2 * e_fxfy) / 2

    # L = E[Var(f(Y)|X)] = E[(f(Y1)-f(Y2))^2]/2
    ell = sum(pi[x] * (m2[x] - m1[x] * m1[x]) for x in range(n))

    # U = E[(f(X)-mu_G)^2] with mu_G = E[f(Y)|Y ~ K^t(start)]
    mu_g = m1[start]
    u = sum(pi[x] * (f[x] - mu_g) * (f[x] - mu_g) for x in range(n))
    return v, d, ell, u


def compute(pi, k, f, t, start=0, check_stationary=True):
    pi = [F(p) for p in pi]
    f = [F(v) for v in f]
    k = [[F(v) for v in row] for row in k]
    if check_stationary and not row_stationary(pi, k):
        raise RuntimeError("pi is not stationary")
    a = moments_sums(pi, k, f, t, start)
    b = moments_matrix(pi, k, f, t, start)
    if a != b:
        raise RuntimeError("sum and matrix moments disagree")
    return a


def row(id_, v, d, ell, u):
    def s(x):
        return None if x is None else str(x)

    return {"id": id_, "V": s(v), "D": s(d), "L": s(ell), "U": s(u)}


def kernel_slow():
    # states: 0=00, 1=01, 2=10, 3=11 with A = s//2, C = s%2
    # resample A fair; retain C w.p. 999/1000 else redraw fair
    p_ret = Fraction(999, 1000)
    p_same = p_ret + (1 - p_ret) / 2
    p_flip = (1 - p_ret) / 2
    k = zeros(4)
    for s in range(4):
        c = s % 2
        for sp in range(4):
            cp = sp % 2
            pc = p_same if cp == c else p_flip
            k[s][sp] = Fraction(1, 2) * pc
    pi = [Fraction(1, 4)] * 4
    f = [Fraction((s // 2) + (s % 2), 2) for s in range(4)]
    return pi, k, f


def kernel_cycle(eps):
    eps = F(eps)
    n = 3
    k = zeros(n)
    for i in range(n):
        k[i][(i + 1) % n] += 1 - eps
        for j in range(n):
            k[i][j] += eps / n
    pi = [Fraction(1, 3)] * 3
    f = [Fraction(1), Fraction(0), Fraction(0)]
    return pi, k, f


def kernel_pin(q):
    # pi_B(X=1) = q; retain w.p. 2/3 else redraw pi_B
    q = F(q)
    pi = [1 - q, q]
    k = zeros(2)
    retain = Fraction(2, 3)
    redraw = Fraction(1, 3)
    for x in range(2):
        for y in range(2):
            k[x][y] = (retain if y == x else Fraction(0)) + redraw * pi[y]
    f = [Fraction(0), Fraction(1)]
    return pi, k, f


def mutation_reset():
    # pi(1)=1/10, f=X, K uniform reset (noninvariant)
    pi = [Fraction(9, 10), Fraction(1, 10)]
    k = [[Fraction(1, 2), Fraction(1, 2)], [Fraction(1, 2), Fraction(1, 2)]]
    f = [Fraction(0), Fraction(1)]
    return pi, k, f


def main():
    rows = []

    pi, k, f = kernel_slow()
    for t in (1, 10, 20, 50):
        v, d, ell, u = compute(pi, k, f, t, start=0)
        rows.append(row("slow-%d" % t, v, d, ell, u))

    for eps, label in (
        (Fraction(1, 10), "cycle-1/10"),
        (Fraction(1, 2), "cycle-1/2"),
        (Fraction(9, 10), "cycle-9/10"),
    ):
        pi, k, f = kernel_cycle(eps)
        v, d, ell, u = compute(pi, k, f, 1, start=0)
        rows.append(row(label, v, d, ell, u))

    pin_data = {}
    for b, q in ((0, Fraction(1, 4)), (1, Fraction(3, 4))):
        pi, k, f = kernel_pin(q)
        for t in (1, 3):
            v, d, ell, u = compute(pi, k, f, t, start=0)
            pin_data[(b, t)] = (v, d, ell, u)
            rows.append(row("pin-%d-%d" % (b, t), v, d, ell, u))

    w0, w1 = Fraction(1, 4), Fraction(3, 4)
    for t in (1, 3):
        v = w0 * pin_data[(0, t)][0] + w1 * pin_data[(1, t)][0]
        d = w0 * pin_data[(0, t)][1] + w1 * pin_data[(1, t)][1]
        ell = w0 * pin_data[(0, t)][2] + w1 * pin_data[(1, t)][2]
        u = w0 * pin_data[(0, t)][3] + w1 * pin_data[(1, t)][3]
        rows.append(row("pin-average-%d" % t, v, d, ell, u))

    # (iv) mutations
    # constant f=1/2; G1 fair bit, G2=1-G1 => U=-1/4
    rows.append(row("mutation-antithetic", Fraction(0), None, None, Fraction(-1, 4)))

    # G1=G2=X fair, f=X => U=0, V=1/4
    rows.append(row("mutation-shared", Fraction(1, 4), None, None, Fraction(0)))

    # noninvariant uniform reset, pi(1)=1/10, f=X => L=1/4 > V=9/100
    pi, k, f = mutation_reset()
    v, d, ell, u = compute(pi, k, f, 1, start=0, check_stationary=False)
    rows.append(row("mutation-noninvariant", v, None, ell, None))

    rows.sort(key=lambda r: r["id"])
    print(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
