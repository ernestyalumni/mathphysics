import sys
from fractions import Fraction as F
from math import ceil

Q = 10**45
T = 10**24


def cl(x):
    return -1 if x is None else ceil(x * T)


def main():
    groups = {}
    with open(sys.argv[1]) as f:
        for line in f:
            s = line.split()
            if len(s) < 7:
                continue
            p, n, k, h, u, v, z = map(int, s[:7])
            groups.setdefault((p, n), {})[k] = (u, v, z)
    for (p, n) in sorted(groups):
        res = []
        for k in sorted(groups[(p, n)]):
            u, v, z = groups[(p, n)][k]
            A = F(u, Q)
            B = F(v, Q)
            C = F(z, Q)
            m = k + 1
            D = m * (m + 1) * (2 * m + 1) // 6
            R = F(D - 1, Q) if n > 0 else F(0)
            g = C * (A + R)
            E = 24 * p ** 3
            U = p * E * A * B ** (3 if p == 2 else 4)
            V = E * A * B ** 4
            J = X = Y = G = None
            if g < 1:
                w = min(F(1), (B + (1 + g) ** 5 - 1) / (1 - g) ** 5)
                t3 = A * w ** 3 + R
                t4 = A * w ** 4 + R
                if p == 2:
                    J = 48 * p ** 4 * (t3 + t4)
                else:
                    J = 96 * p ** 4 * t4
                X = 9 * E * t4
                Y = 6 * E * t4
                if X < F(1, 2):
                    G = 3 * p * E * t4 / (F(1, 2) - X)
            res.append((k, J, G, U))
            print("row", p, n, k, cl(J), cl(X), cl(Y), cl(G), cl(U), cl(V))
        for a, d in [(360, 1000), (1000000, 1000000), (10000000000, 1000000000)]:
            kJ = kG = kU = -1
            for k, J, G, U in res:
                if kJ < 0 and J is not None and J <= F(1, a):
                    kJ = k
                if kG < 0 and G is not None and G <= F(1, d):
                    kG = k
                if kU < 0 and U <= F(1, d):
                    kU = k
            print("sel", p, n, a, d, kJ, kG, kU)


main()
