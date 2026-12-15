from fractions import Fraction as Fr
import sys, itertools

def main():
    degs = {}
    HHa = {}
    WHa = {}
    PHa = {}

    def add(dct, key, M, T, L, J):
        U = []
        for i in range(M + 1):
            if i == 0:
                U.append(Fr(T))
            elif i == 1:
                U.append(Fr(min(T, L)))
            else:
                U.append(min(Fr(T), Fr(L, i), Fr(J, i * (i - 1))))
        agg = dct.setdefault(key, [Fr(0)] * (M + 1))
        for i in range(M):
            agg[i] += U[i] - U[i + 1]
        agg[M] += U[M]

    with open(sys.argv[1]) as fh:
        for line in fh:
            t = line.split()
            if not t:
                continue
            if t[0] == 'degree':
                n = int(t[1])
                degs[n] = degs.get(n, 0) + sum(int(v) for v in t[2:10])
            elif t[0] == 'pair':
                n, m, T, L, J, T0, L0, J0 = map(int, t[1:9])
                if n >= 6 and m >= 6:
                    add(HHa, n + m, (n + m) // 2, T, L, J)
                if n == 4 and m >= 6:
                    add(WHa, 4 + m, (4 + m) // 2, T - T0, L - L0, J - J0)
                    add(PHa, m, m, T0, L0, J0)

    combos = [sum(p) for p in itertools.product([2, 0, -2, 0], repeat=3)]

    def h(t):
        return t * (48 + t * t) / (192 + 12 * t * t)

    def cdiv(a, b):
        return -((-a) // b)

    cache = {}

    def compute(k):
        if k in cache:
            return cache[k]
        b = Fr(k, 1000)
        x = h(b)
        r = h(4 * b)
        y = h(3 * b)
        u = 4 * b * r / 6
        F = sum((x ** n) * v for n, v in degs.items() if 4 <= n <= 48)
        det = (1 - x * x) ** 128
        for c in combos:
            det *= (1 + 5 * x * x - x * c)
        R = 1 / (det * det) - 1 - F
        d = {}
        for j in range(1, 5):
            a = y ** j
            z = x * a
            w = (1 - z) ** 3
            d[j] = (2 * a / w + 2 * x * (1 / w - 1)) / (2 - (1 + z) / w)
        V = 1 + 3 * u + d[4] ** 2
        c0 = (1 + 3 * u ** 4) ** 2
        LL = x ** 8 * (192 * V * V + 2304 * V * d[3] ** 2 + 34368 * V * d[4] ** 2
                       + 48 * c0 + 192 * min(c0, 16 * r ** 8) + 528 * min(c0, 16 * r ** 16))
        HH = Fr(0)
        for s, A in HHa.items():
            M = s // 2
            tot = Fr(0)
            for i in range(M + 1):
                tot += A[i] * r ** (2 * cdiv(M - i, 2))
            HH += x ** s * tot
        WH = Fr(0)
        for s, A in WHa.items():
            M = s // 2
            tot = Fr(0)
            for i in range(M + 1):
                tot += A[i] * r ** (2 * cdiv(M - i, 2))
            WH += x ** s * tot
        PH = Fr(0)
        for m, A in PHa.items():
            tot = Fr(0)
            for i in range(m + 1):
                c = V * r ** (2 * cdiv(m - i, 4)) / 4
                if i < 4:
                    c = min(c, d[4 - i] ** 2 / 4)
                tot += A[i] * c
            PH += x ** (4 + m) * tot
        Bt = 2 * F * R + R * R
        cost = 2 * (LL + 2 * PH + 2 * WH + HH + Bt)
        res = (F, R, LL, 2 * PH, 2 * WH, HH, Bt, cost)
        cache[k] = res
        return res

    def ce(v):
        v = v * 10 ** 15
        return cdiv(v.numerator, v.denominator)

    for k in [0, 100, 300, 395, 450, 500, 523, 545, 550, 575, 600, 610, 620, 630,
              640, 650, 675, 700, 725, 750]:
        res = compute(k)
        print('row', k, *[ce(v) for v in res])

    for dd in (45, 80):
        lim = Fr(1, dd)
        lo, hi = -1, 751
        # invariant: lo passes (or -1), hi fails (or 751)
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if compute(mid)[7] < lim:
                lo = mid
            else:
                hi = mid
        a = lo
        ca = ce(compute(a)[7]) if a >= 0 else -1
        cb = ce(compute(a + 1)[7]) if 0 <= a + 1 <= 750 else -1
        print('edge', dd, a, ca, cb)

main()
