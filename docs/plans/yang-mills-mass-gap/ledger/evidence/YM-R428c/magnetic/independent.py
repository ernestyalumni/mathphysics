import sys
import math
from fractions import Fraction
from collections import defaultdict

Q = 10**45
S = 10**22
SC = 10**20


def down(x):
    x = Fraction(x)
    return (x.numerator * SC) // x.denominator


def up(x):
    x = Fraction(x)
    return -((-x.numerator * SC) // x.denominator)


def is_prime(n):
    if n < 2:
        return False
    small = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53]
    for p in small:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in small:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def read_rows(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            t = line.split()
            if not t or t[0].startswith("#"):
                continue
            rows.append([int(x) for x in t])
    return rows


def popcount(x):
    return bin(x).count("1")


def rot(f):
    if f == 8:
        return 8
    return ((f << 1) & 7) | (f >> 2)


def main():
    meta_rows = read_rows(sys.argv[1])
    res_rows = read_rows(sys.argv[2])

    meta = {}
    for r in meta_rows:
        assert len(r) == 14
        rid = r[0]
        assert rid not in meta
        meta[rid] = {
            "N": r[1], "q": r[2], "d": r[3], "b": r[4], "limit": r[5],
            "h": r[6:13], "A": r[13],
        }

    resid = defaultdict(list)
    for r in res_rows:
        assert len(r) == 10
        resid[r[0]].append((r[1], r[2:10]))

    inv8cache = {}
    coeffs = {}
    for rid in meta:
        assert rid in resid
        limit = meta[rid]["limit"]
        primes = [p for p, _ in resid[rid]]
        assert len(set(primes)) == len(primes)
        residues = []
        for P, v in resid[rid]:
            assert P > 2 and is_prime(P)
            for x in v:
                assert 0 <= x < P
            inv8 = pow(8, -1, P)
            cs = []
            for f in range(8):
                tot = 0
                for m in range(8):
                    sgn = -1 if popcount(m & f) & 1 else 1
                    tot += sgn * v[m]
                cs.append(tot * inv8 % P)
            residues.append((P, cs))
        M = 1
        for P, _ in residues:
            M *= P
        assert M > limit
        c = []
        for f in range(8):
            x = 0
            for P, cs in residues:
                Mi = M // P
                x += cs[f] * Mi * pow(Mi, -1, P)
            x %= M
            assert 0 <= x <= limit
            c.append(x)
        assert sum(c) <= limit
        coeffs[rid] = c
        print("raw", rid, *c)

    groups = defaultdict(dict)
    for rid, m in meta.items():
        key = (m["N"], m["q"])
        assert m["d"] not in groups[key]
        groups[key][m["d"]] = rid

    curve_data = defaultdict(dict)

    for (N, q), drows in sorted(groups.items()):
        assert q > 0 and q % 2 == 0
        half = q // 2
        assert set(drows.keys()) == set([-1] + list(range(0, half + 1)))
        base = meta[drows[-1]]
        for d, rid in drows.items():
            m = meta[rid]
            assert m["h"] == base["h"] and m["A"] == base["A"]
        B = {}
        for d, rid in drows.items():
            b = meta[rid]["b"]
            assert b > 0
            den = Fraction(S**24 * b**4)
            c = coeffs[rid]
            row = [Fraction(x) / den for x in c]
            row.append(sum(row))
            B[d] = row

        A = Fraction(base["A"], Q)
        r = [min(Fraction(1), Fraction(h + 1, Q)) for h in base["h"]]
        eps = Fraction(1, S) + Fraction(q, Q)
        e = A * r[6] ** (q - 1) + 90 * eps
        denom = 1 - 24 * e
        assert denom > 0
        Zup = B[-1][8] / denom
        L0 = list(B[-1])
        U0 = [L0[f] + Zup - B[-1][8] for f in range(9)]
        for f in range(9):
            assert L0[f] <= U0[f]

        L = {}
        U = {}
        for d in range(0, half + 1):
            m = q - d
            g = A * r[6] ** (m - 1) * r[5] ** d
            H = g + sum((i + 1) ** 2 * r[i] ** m * r[max(i - 1, 0)] ** d
                        for i in range(6))
            Y = 4 * Zup * (4 * (g + 91 * eps) * H**3 + 20 * e * H**4)
            L[d] = []
            U[d] = []
            for f in range(9):
                lo = B[d][f]
                hi = min(B[d][f] + Y, 4 * U0[f])
                assert lo <= hi
                L[d].append(lo)
                U[d].append(hi)
                print("plane", N, q, d, f, down(lo), up(hi))

        CL = []
        CU = []
        for f in range(9):
            f1 = rot(f)
            f2 = rot(f1)
            sl = Fraction(0)
            su = Fraction(0)
            for d in range(0, half + 1):
                cd = 1 if d == 0 or d == half else 2
                sl += cd * (L[d][f] + L[d][f1] + L[d][f2])
                su += cd * (U[d][f] + U[d][f1] + U[d][f2])
            CL.append(q * sl)
            CU.append(q * su)
            assert CL[f] <= CU[f]
        for f in range(9):
            assert L0[f] <= U0[f]
            print("response", N, q, f, down(L0[f]), up(U0[f]),
                  down(CL[f]), up(CU[f]))
            print("basis", N, q, f, L0[f], U0[f], CL[f], CU[f])

        assert U0[8] > 0 and L0[8] > 0
        lq = CL[8] / U0[8]
        uq = CU[8] / L0[8]
        assert lq <= uq
        curve_data[N][q] = (lq, uq)

    for N in sorted(curve_data):
        qs = curve_data[N]
        for q in sorted(qs):
            if 2 * q in qs:
                lq, uq = qs[q]
                l2, u2 = qs[2 * q]
                Lo = 2 * lq - u2
                Hi = 2 * uq - l2
                assert Lo <= Hi
                if Lo > 0:
                    sign = 1
                elif Hi < 0:
                    sign = -1
                else:
                    sign = 0
                print("curve", N, q, down(Lo), up(Hi), sign)


main()
