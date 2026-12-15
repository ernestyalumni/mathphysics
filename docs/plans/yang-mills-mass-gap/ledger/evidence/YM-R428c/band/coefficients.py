import sys
from fractions import Fraction as F

def main():
    ms = (0, 9, 12, 13, 16)
    for L in (6, 8, 12, 16, 0):
        N = 3 * L ** 3
        value = {}
        for h in (0, 1, 2):
            w = {m: F(0) for m in ms}
            w[0] += F(1, 4)
            if h == 0:
                w[16] += F(1, 4)
                w[9] += 12 * F(1, 16)
                w[13] += 12 * F(3, 16)
                w[12] += (N - 13) * F(1, 4)
            elif h == 1:
                w[9] += F(1, 16)
                w[13] += F(3, 16)
            else:
                w[12] += F(1, 4)
            v = F(0)
            for m in ms:
                print("weight", L, h, m, w[m].numerator, w[m].denominator)
                v += w[m] / (6 - m)
            if h == 0:
                v += F(N, 24)
            value[h] = v
            print("effective", L, h, v.numerator, v.denominator)
        v12 = value[0] + 12 * value[1] + (N - 13) * value[2]
        print("branch", L, 12, v12.numerator, v12.denominator)
        v0 = value[0] - value[2]
        print("branch", L, 0, v0.numerator, v0.denominator)

    es = (9, 12, 13, 16)
    A = dict(zip(es, (8, 16, 12, 9)))
    b = dict(zip(es, (F(1, 4), F(1, 2), F(3, 8), F(1, 2))))
    r = dict(zip(es, (2, 2, 2, 1)))
    back = [r[e] * b[e] * 4 / A[e] / 6 for e in es]
    mb = max(back)
    tot = F(0)
    for e, c, f in zip((9, 13, 16), (12, 12, 1), (F(1, 4), F(1, 2), F(1, 2))):
        tot += c * A[e] * f * abs(12 - e) / (4 * 36)
    print("links", mb.numerator, mb.denominator, tot.numerator, tot.denominator)

main()
