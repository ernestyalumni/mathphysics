"""L4e. Local Qwythos-9B-Q5_K_M sign and parity contraction.
Atlas fixed four rounding/index issues before any calculation. Reuse
Kimi L2c ceiling primitives and the same exact Fraction inputs.
"""
import math
from fractions import Fraction
from other_bounds import ceil_frac, ceil_div

H = 10**30
Q = 2**60

def signbit(labels):
    x = [0, 0, 0]
    result = 0
    for e in range(12):
        i = e // 4
        a = e % 2
        b = (e // 2) % 2
        x[(i + 1) % 3] = a
        x[(i + 2) % 3] = b
        start = i + 1
        suffix_sum = sum(x[start:])
        result = (result + labels[e] * suffix_sum) & 1
    return result

def envelope(mass, rows):
    def ceil_sqrt_frac(a, b):
        g = math.isqrt(a // b)
        return g + int(g * g * b < a)

    out = [0, 0, 0, 0]
    for k in range(4, 81):
        term1 = ceil_sqrt_frac(rows[k], 48 * Q * Q)
        num2 = mass * (400 * k + 560) ** 2
        term2 = ceil_sqrt_frac(num2, Q * Q)
        out.append(min(H, term1 + term2 + 2))
    return out

def tails(s):
    u = Fraction(6, 1) * s
    w = [Fraction(1, 1)]
    fact = 1
    for n in range(1, 202):
        fact *= n
        w.append(u ** n / fact)
    Z = sum(w[:201])
    d = w[201] / (1 - u / 202)
    T = [(0, 0), (0, 0)]
    for h in range(2, 163):
        row = [0, 0]
        for r in range(2):
            s_tail = 0
            for n in range(h, 201):
                if n % 2 == r:
                    s_tail += w[n]
            row[r] = ceil_frac((d + s_tail) * H / Z)
        T.append(tuple(row))
    end = ceil_frac(((u * u) / 2) * ceil_frac((1 - sum(w[:81]) / (Z + d)) * H))
    return T, end

def contraction(M, T, end):
    F = [[0, 0], [0, 0]]
    for r in range(2):
        for q in range(2):
            s = 0
            for k in range(4, 81):
                mk = M[r][k]
                if mk == 0:
                    continue
                for l in range(4, 81):
                    sl = k + l + 2
                    idx = (r + q) % 2
                    s += mk * M[q][l] * T[sl][idx]
            F[r][q] = s

    if F[1][0] != F[0][1]:
        raise ValueError("Symmetry check failed")

    A = F[0][0]
    b = F[0][1]
    C = F[1][1]

    diff_sq = (A - C) ** 2 + 4 * b * b
    sqrt_diff = math.isqrt(diff_sq)
    if sqrt_diff * sqrt_diff < diff_sq:
        sqrt_diff += 1

    cost = end + ceil_div(A + C + sqrt_diff, 2 * H * H)
    return A, b, C, end, cost
