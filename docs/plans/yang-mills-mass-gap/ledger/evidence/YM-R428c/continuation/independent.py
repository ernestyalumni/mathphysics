import sys
import os
from fractions import Fraction
from math import gcd, lcm

N = 10 ** 18
D = 420 ** 4


def inertia(M):
    """Exact (pos, neg, zero) of a symmetric integer matrix by fraction-free
    symmetric elimination with pivoting and a congruence fallback for zero pivots."""
    n = len(M)
    M = [list(r) for r in M]
    pos = neg = zero = 0
    prev = 1
    prev_sign = 1
    k = 0
    while k < n:
        piv = None
        for l in range(k, n):
            if M[l][l] != 0:
                piv = l
                break
        if piv is None:
            found = None
            for i in range(k, n):
                for j in range(i + 1, n):
                    if M[i][j] != 0:
                        found = (i, j)
                        break
                if found:
                    break
            if not found:
                zero = n - k
                break
            i, j = found
            # real congruence: row_i += row_j, col_i += col_j
            for t in range(k, n):
                M[i][t] += M[j][t]
            for t in range(k, n):
                M[t][i] += M[t][j]
            piv = i
        if piv != k:
            M[k], M[piv] = M[piv], M[k]
            for row in M:
                row[k], row[piv] = row[piv], row[k]
        p = M[k][k]
        s = 1 if p > 0 else -1
        if s * prev_sign > 0:
            pos += 1
        else:
            neg += 1
        rowk = M[k]
        for i in range(k + 1, n):
            mik = M[i][k]
            Mi = M[i]
            for j in range(i, n):
                v = (p * Mi[j] - mik * rowk[j]) // prev
                Mi[j] = v
                M[j][i] = v
        prev = p
        prev_sign = s
        k += 1
    return pos, neg, zero


_cache = {}


def solve_kth(A, B, k):
    """Exact (floor, ceil) of N*lambda_k (1-indexed) of pencil (A, B), B positive definite."""
    n = len(A)
    if k > n:
        return None
    key = (tuple(map(tuple, A)), tuple(map(tuple, B)), k)
    if key in _cache:
        return _cache[key]
    g = 0
    for r in A:
        for x in r:
            g = gcd(g, x)
    for r in B:
        for x in r:
            g = gcd(g, x)
    if g > 1:
        A = [[x // g for x in r] for r in A]
        B = [[x // g for x in r] for r in B]
    NA = [[N * x for x in r] for r in A]

    def Q(m):
        return [[NA[i][j] - m * B[i][j] for j in range(n)] for i in range(n)]

    lo = -13 * N
    hi = 110 * N
    while hi - lo > 1:
        mid = (lo + hi) // 2
        _, ng, _ = inertia(Q(mid))
        if ng < k:
            lo = mid
        else:
            hi = mid
    _, ng, zr = inertia(Q(lo))
    res = (lo, lo) if ng + zr >= k else (lo, lo + 1)
    _cache[key] = res
    return res


def self_test():
    I2 = [[1, 0], [0, 1]]
    I3 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    A = [[1, 0, 0], [0, 1, 0], [0, 0, 3]]
    assert solve_kth(A, I3, 1) == (N, N)
    assert solve_kth(A, I3, 2) == (N, N)
    assert solve_kth(A, I3, 3) == (3 * N, 3 * N)
    A = [[0, 1], [1, 0]]
    assert solve_kth(A, I2, 1) == (-N, -N)
    assert solve_kth(A, I2, 2) == (N, N)
    assert solve_kth([[2]], [[3]], 1) == (666666666666666666, 666666666666666667)
    A = [[2, 1], [1, 0]]
    assert solve_kth(A, I2, 1) == (-414213562373095049, -414213562373095048)
    assert solve_kth(A, I2, 2) == (2414213562373095048, 2414213562373095049)
    B = [[2, 1], [1, 2]]
    A = [[4, 2], [2, 4]]
    assert solve_kth(A, B, 1) == (2 * N, 2 * N)
    assert solve_kth(A, B, 2) == (2 * N, 2 * N)
    assert inertia([[0, 0], [0, 0]]) == (0, 0, 2)
    assert inertia([[0, 1], [1, 0]]) == (1, 1, 0)
    assert inertia([[1, 1], [1, 1]]) == (1, 0, 1)
    _cache.clear()


def form(M, u, v):
    return sum(a * b * M[i][j] for i, a in u for j, b in v)


def parse_data(text):
    data = {}
    for line in text.splitlines():
        parts = line.split()
        if len(parts) != 7:
            continue
        d, J, i, j, g, k, s = map(int, parts)
        if (d, J) not in data:
            data[(d, J)] = tuple([[0] * 80 for _ in range(80)] for _ in range(3))
        for mat, val in zip(data[(d, J)], (g, k, s)):
            mat[i][j] = val
            mat[j][i] = val
    return data


def parse_rows(text):
    r = {}
    for line in text.splitlines():
        parts = line.split()
        if len(parts) != 5:
            continue
        d = int(parts[0])
        i = int(parts[1])
        r[(d, i)] = int(parts[4])
    return r


def block_eigs(cols, mats, p, q, ks):
    Gm, Km, Sm = mats
    n = len(cols)
    Gg = [[form(Gm, cols[a], cols[b]) for b in range(n)] for a in range(n)]
    kept = []
    for a in range(n):
        idx = kept + [a]
        sub = [[Gg[x][y] for y in idx] for x in idx]
        if inertia(sub)[2] == 0:
            kept.append(a)
    m = len(kept)
    A = [[0] * m for _ in range(m)]
    B = [[0] * m for _ in range(m)]
    for x in range(m):
        for y in range(x, m):
            u = cols[kept[x]]
            v = cols[kept[y]]
            kv = form(Km, u, v)
            sv = form(Sm, u, v)
            A[x][y] = A[y][x] = 2 * D * q * kv - p * sv
            B[x][y] = B[y][x] = 2 * D * q * Gg[kept[x]][kept[y]]
    out = []
    for k in ks:
        res = solve_kth(A, B, k)
        out.append(res if res is not None else ("NA", "NA"))
    return m, out


def main():
    self_test()
    t1 = sys.argv[1]
    t2 = sys.argv[2]
    if os.path.isfile(t1):
        with open(t1) as f:
            t1 = f.read()
    if os.path.isfile(t2):
        with open(t2) as f:
            t2 = f.read()
    data = parse_data(t1)
    rr = parse_rows(t2)

    nodes = [Fraction(0), Fraction(1, 64), Fraction(1, 32), Fraction(1, 16)]
    nodes += [Fraction(j, 8) for j in range(1, 17)]
    F5 = [Fraction(0), Fraction(1, 2), Fraction(1), Fraction(3, 2), Fraction(2)]
    sets = {
        'T': [Fraction(0), Fraction(1), Fraction(2)],
        'X': [Fraction(0), Fraction(1, 2), Fraction(1), Fraction(3, 2)],
        'Y': [Fraction(0), Fraction(1, 2), Fraction(1), Fraction(3, 2), Fraction(7, 4)],
        'R': F5,
    }

    def basis_cols(xs):
        ords = sorted(nodes.index(x) for x in xs)
        return [(t, [(4 * o + t, 1)]) for o in ords for t in range(4)]

    def lagrange_cols(c, d):
        w = []
        for n_, xn in enumerate(F5):
            val = Fraction(1)
            for m_, xm in enumerate(F5):
                if m_ != n_:
                    val *= (c - xm) / (xn - xm)
            w.append(val)
        cols = []
        for t in range(4):
            co = {}
            for n_, xn in enumerate(F5):
                idx = 4 * nodes.index(xn) + t
                co[idx] = w[n_] / rr.get((d, idx), 1)
            L = 1
            for v in co.values():
                L = lcm(L, v.denominator)
            cols.append((t, [(idx, int(v * L)) for idx, v in sorted(co.items())]))
        return cols

    out_lines = []
    for c in nodes[1:]:
        p, q = c.numerator, c.denominator
        for fam in 'DFLTXYR':
            for J in range(1, 6):
                for d in (12, 16, 20):
                    mats = data[(d, J)]
                    if fam == 'D':
                        cols = basis_cols([c])
                    elif fam == 'F':
                        near = min(F5, key=lambda x: (abs(c - x), x))
                        cols = basis_cols([near])
                    elif fam == 'L':
                        cols = lagrange_cols(c, d)
                    else:
                        cols = basis_cols(sets[fam])
                    ga = [v for t, v in cols if t in (0, 1)]
                    ee = [v for t, v in cols if t == 2]
                    tt = [v for t, v in cols if t == 3]
                    rga, (g1, g2) = block_eigs(ga, mats, p, q, (1, 2))
                    re_, (e1,) = block_eigs(ee, mats, p, q, (1,))
                    rt, (t1_,) = block_eigs(tt, mats, p, q, (1,))
                    vals = [g1, g2, e1, t1_]
                    nums = []
                    for lo_hi in vals:
                        nums.extend(lo_hi)
                    line = "%s %s %d %d %d %d %d %s" % (
                        str(c), fam, J, d, rga, re_, rt,
                        " ".join(str(x) for x in nums))
                    out_lines.append(line)
    sys.stdout.write("\n".join(out_lines) + "\n")


if __name__ == "__main__":
    main()
