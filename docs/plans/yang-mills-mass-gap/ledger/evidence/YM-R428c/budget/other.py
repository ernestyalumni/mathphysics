"""L6g second calculation. Character recurrence and exact polynomial powers."""
from functools import lru_cache
from fractions import Fraction as Q
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paritypower import counts

# q and beta written separately from the production grid.
inputs = {4:['2.04'], 6:['2.27','2.3898'], 8:['2.37','2.4734'],
          16:['2.60','1','2','4','8','16','32','64'],
          32:['3','2.3898'], 64:['4','2.3898'], 2:['1']}


def threshold(q, beta, stride, t, halve):
    z = 1+Q(t, 16)
    val = Q(9, 2)*stride*Q(beta)*(z+1/z-2)
    u = -((-val)//1)
    sites = (2*q)**3
    product = (3*sites//stride)*2*q
    power = 0
    while 2**power < product:
        power += 1
    return u+power+3+10+int(halve)


@lru_cache(None)
def coeff(k, n):
    if n == 0:
        return Q(1)
    t = (1+Q(k, 16))**2
    if n == 1:
        return t+1/t
    return (t+1/t)*coeff(k, n-1)-coeff(k, n-2)


def find_cap(q, b, halve):
    for n in range(1, 513):
        for k in range(1, 25):
            h = threshold(q, b, 1, k, halve)
            if coeff(k, n) >= (n+1)*2**h:
                return n-1, k
    raise ValueError('cap beyond search bound')


@lru_cache(None)
def power_ratio(k, n, d):
    v = coeff(k, n)/(n+1)
    return v.numerator**d, v.denominator**d


@lru_cache(None)
def cost(k, n, d, h):
    num, den = power_ratio(k, n, d)
    first, last = 0, 1
    while den << (last*h) <= num:
        last *= 2
    while last-first > 1:
        middle = (first+last)//2
        if den << (middle*h) <= num:
            first = middle
        else:
            last = middle
    assert den << (first*h) <= num < den << (last*h)
    return first


def evaluate(q, beta, m, d, k, ref, cap, k0, k1, h, costs):
    ev, od = counts(costs, m, d)
    assert ev > 0 and od >= 0
    print(q, beta, m, d, k, ref, cap, k0, k1, h, *costs, ev, od)


def main():
    for m, d, cap in ((8,32,4), (17,64,6)):
        evaluate(0, '0', m, d, 0, cap, cap, 0, 0, 0, [0]*(cap+1))
    for q in inputs:
        for beta in inputs[q]:
            ref, k0 = find_cap(q, beta, False)
            cap, k1 = find_cap(q, beta, True)
            for k in range(1, 25):
                for d in (32,64,96):
                    for m in range(8,129):
                        if (q*q*q) % m == 0:
                            h = threshold(q, beta, m, k, True)
                            weights = [cost(k, n, d, h) for n in range(cap+1)]
                            evaluate(q, beta, m, d, k, ref, cap, k0, k1, h, weights)


if __name__ == '__main__':
    main()
