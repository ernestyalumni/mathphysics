import sys
from fractions import Fraction
from math import isqrt, factorial

try:
    sys.set_int_max_str_digits(0)
except AttributeError:
    pass


def dfodd(n):
    r = 1
    for k in range(1, n + 1, 2):
        r *= k
    return r


def lower_i(l, b):
    s = Fraction(0)
    for j in range(25):
        den = (2 ** j) * factorial(j) * dfodd(2 * l + 2 * j + 1)
        s += (b ** (l + 2 * j)) / den
    return s


def upper_i0(b):
    j = 25
    den = (2 ** j) * factorial(j) * dfodd(2 * j + 1)
    term = (b ** (2 * j)) / den
    return lower_i(0, b) + term / (1 - b * b / (52 * 53))


def root_up(x, k, places):
    if x == 0:
        return Fraction(0)
    N, Dn = x.numerator, x.denominator
    scale = 10 ** (places * k)
    target = N * scale
    t = int(round(float(x) ** (1.0 / k) * 10 ** places)) if False else 0
    # integer k-th root of target/Dn, then adjust
    v = target // Dn
    if k == 2:
        t = isqrt(v)
    else:
        t = isqrt(isqrt(v))
    while t ** k * Dn < target:
        t += 1
    while t > 0 and (t - 1) ** k * Dn >= target:
        t -= 1
    return Fraction(t, 10 ** places)


def up2(x):
    return root_up(x, 2, 18)


def up4(x):
    return root_up(x, 4, 18)


def ceil_scaled(x):
    return -((-x.numerator * 10 ** 15) // x.denominator)


def legendre_polys(n):
    P = [[Fraction(1)], [Fraction(0), Fraction(1)]]
    for l in range(1, n):
        a = [Fraction(0)] * (l + 2)
        for k, c in enumerate(P[l]):
            a[k + 1] += Fraction(2 * l + 1, l + 1) * c
        for k, c in enumerate(P[l - 1]):
            a[k] -= Fraction(l, l + 1) * c
        P.append(a)
    return P


def main():
    betas_ok = [Fraction(0), Fraction(3, 5), Fraction(6, 5), Fraction(7, 5),
                Fraction(3, 2), Fraction(8, 5), Fraction(2)]
    entries = []
    seen = {}
    with open(sys.argv[1]) as f:
        for line in f:
            parts = line.split()
            if not parts:
                continue
            if len(parts) != 6:
                sys.exit(1)
            bn, bd, m, K, rn, rd = [int(t) for t in parts]
            if bn < 0 or bd <= 0 or m < 0 or K < 0 or rn < 0 or rd <= 0:
                sys.exit(1)
            beta = Fraction(bn, bd)
            R = Fraction(rn, rd)
            if beta not in betas_ok or m not in (1, 2) or K not in (3, 4):
                sys.exit(1)
            if R <= 0:
                sys.exit(1)
            if beta == 0 and R != 1:
                sys.exit(1)
            key = (beta, m, K)
            if key in seen:
                sys.exit(1)
            seen[key] = True
            entries.append((beta, m, K, R))
    for b in betas_ok:
        for m in (1, 2):
            for K in (3, 4):
                if (b, m, K) not in seen:
                    sys.exit(1)

    P = legendre_polys(12)
    cache = {}

    def beta_data(beta):
        if beta in cache:
            return cache[beta]
        coef = [beta ** n / factorial(n) for n in range(13)]
        p1 = sum(coef)
        c = []
        for l in range(13):
            s = Fraction(0)
            for n in range(13):
                for k, pk in enumerate(P[l]):
                    if pk != 0 and (n + k) % 2 == 0:
                        s += coef[n] * pk * Fraction(1, n + k + 1)
            c.append(s)
        if sum((2 * l + 1) * c[l] for l in range(13)) != p1:
            sys.exit(1)
        u2 = upper_i0(2 * beta)
        A = Fraction(0)
        for l in range(9):
            A += (2 * l + 1) * lower_i(l, beta) ** 2 * lower_i(l, 2 * beta) ** 2 / u2
        B = up2(u2 ** 2 * upper_i0(4 * beta))
        cache[beta] = (p1, c, A, B)
        return cache[beta]

    out = []
    for beta, m, K, R in entries:
        p1, c, A, B = beta_data(beta)
        a = p1 ** m * max(c[K + 1:13]) * c[0] ** (m - 1)
        b = (p1 ** m - sum((2 * l + 1) * c[l] for l in range(K + 1)) ** m) * c[0] ** m
        x = a ** 3 * b
        if x < 0:
            sys.exit(1)
        eps = (beta ** 13 / factorial(13)) / (1 - beta / 14)
        base = (1 + eps) ** (2 * m) * (up4(R) + up4(x))
        U = base ** (4 // m)
        q = U / (A * A)
        for D in (32, 64, 96):
            for L in (4, 8, 16, 32, 64, 128, 256, 512):
                h = L // 2
                qh1 = q ** (h - 1)
                h2 = D * D * qh1 * q
                h3 = D * qh1 * B / A
                H = min(Fraction(1), h2, h3)
                out.append("%d %d %d %d %d %d %d %d %d %d" % (
                    int(beta * 10), m, K, D, L,
                    ceil_scaled(U), ceil_scaled(q), ceil_scaled(H),
                    int(H < Fraction(1, 2)), int(H < Fraction(1, 10))))
    sys.stdout.write("\n".join(out) + "\n")


main()
