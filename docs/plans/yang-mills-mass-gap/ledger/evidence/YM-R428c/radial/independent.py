"""Blind verification of radial Bessel-ratio quantities (standard library only)."""
from fractions import Fraction as F
from math import floor, ceil

P = 10**70          # integer scale for enclosures
A = 10**24          # floor scale for r_j and h_j
NS = [2500, 5450, 10000, 20000, 23898, 40000, 80000, 160000, 320000,
      640000, 1280000, 2560000]
J = 128


def series(j, xn, xd):
    """Outward-rounded integer enclosure (scale P) of S_j with x = xn/xd = t^2/4."""
    m, lo, up, slo, sup = 0, P, P, 0, 0
    while True:
        if up <= 1 and 2 * xn <= xd * (m + 1) * (j + m + 1):
            sup += 2   # tail from term m on is <= 2 upper units
            break
        slo += lo
        sup += up
        m += 1
        den = xd * m * (j + m)
        lo = lo * xn // den
        up = -(-up * xn // den)
    return slo, sup


def atanh_enc(z):
    """Enclosure (scale P) of atanh(z) for rational z in [0,1/3], geometric tail."""
    a, b = z.numerator, z.denominator
    a2, b2 = a * a, b * b
    pl, pu = P * a // b, -(-P * a // b)
    lo = up = i = 0
    while pu > 1:
        lo += pl // (2 * i + 1)
        up += -(-pu // (2 * i + 1))
        pl = pl * a2 // b2
        pu = -(-pu * a2 // b2)
        i += 1
    return lo, up + 2 * pu   # tail <= pu/(1-z^2) <= 2*pu


AT3 = atanh_enc(F(1, 3))   # ln 2 = 2*atanh(1/3)


def neglog(q):
    """Enclosure (scale P) of -log(q), q rational in (0,1]: reduce by 2, use atanh."""
    k, y = 0, q
    while y < 1:
        y *= 2
        k += 1
    al, au = atanh_enc((y - 1) / (y + 1))
    return 2 * k * AT3[0] - 2 * au, 2 * k * AT3[1] - 2 * al


def cdiv(a, b):
    """Integer ceiling division."""
    return -(-a // b)


def pivot_index(G, m, rho):
    """First nonpositive pivot (1-indexed, 0 if none) of exact symmetric elimination of G - rho*I."""
    M = [[F(G[i][j] - (rho if i == j else 0)) for j in range(m)] for i in range(m)]
    for k in range(m):
        if M[k][k] <= 0:
            return k + 1
        for i in range(k + 1, m):
            f = M[i][k] / M[k][k]
            for j in range(k, m):
                M[i][j] -= f * M[k][j]
    return 0


def run(n):
    """Compute and print all lines for one n."""
    t = F(n, 10000)
    xn, xd = n * n, 4 * 10**8
    S = {j: series(j, xn, xd) for j in range(1, J + 2)}
    hint = {}
    for j in range(1, J + 1):
        rlo = t * S[j + 1][0] / (2 * (j + 1) * S[j][1])
        rup = t * S[j + 1][1] / (2 * (j + 1) * S[j][0])
        fl, fu = floor(A * rlo), floor(A * rup)
        assert fl == fu
        hl = neglog(rup)[0] * A // P
        hu = neglog(rlo)[1] * A // P
        assert hl == hu
        hint[j] = hl
        print("h", n, j, fl, hl)
    H = [0]
    for j in range(1, J + 1):
        H.append(H[-1] + hint[j])
    lower = 8 - 3 * F(H[2] + 2, H[1])
    upper = 8 - 3 * F(H[2], H[1] + 1)
    print("t", n, floor(10**16 * lower), ceil(10**16 * upper))

    def Ysum(i, j):
        return sum((l + 1) * (abs(H[i] + H[j] - H[l]) + i + j)
                   for l in range(abs(i - j), i + j + 1, 2))

    for i in range(1, 65):
        for j in range(i, 65):
            Y = Ysum(i, j)
            print("y", n, i, j, Y,
                  cdiv(10**16 * (H[1] + 1) * Y, (i + 1) * (j + 1) * H[i] * H[j]))
    for m in [1, 2, 4, 6, 8, 12]:
        G = [[(i + 1) * (j + 1) * (H[i] + H[j])
              - sum((l + 1) * H[l] for l in range(abs(i - j), i + j + 1, 2))
              for j in range(1, m + 1)] for i in range(1, m + 1)]
        rho = max(sum((i + 1) * (j + 1) * (i + j) for j in range(1, m + 1))
                  for i in range(1, m + 1))
        print("g", n, m, rho, pivot_index(G, m, rho))


def main():
    """Run all n values."""
    for n in NS:
        run(n)


main()
