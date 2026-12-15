"""L6g production thresholds, direct channel inputs, and reconstruction ranges."""
import itertools
import math
import struct
from fractions import Fraction
from functools import lru_cache

ROWS = ((4,'2.04'), (6,'2.27'), (8,'2.37'), (16,'2.60'), (32,'3'), (64,'4'),
        (2,'1'), (6,'2.3898'), (8,'2.4734'), (16,'1'), (16,'2'), (16,'4'),
        (16,'8'), (16,'16'), (16,'32'), (16,'64'), (32,'2.3898'), (64,'2.3898'))


def ceil_ratio(a):
    return -(-a.numerator//a.denominator)


def charge(q, beta, m, k, h):
    # z+1/z-2 = k^2/[16(16+k)]
    total = 24*q**3
    assert total % m == 0
    a = Fraction(9*m*k*k, 32*(16+k))*Fraction(beta)
    return ceil_ratio(a)+((total//m)*(2*q)-1).bit_length()+13+h


@lru_cache(None)
def ratio(n, k):
    a, b = 16+k, 16
    return (a**(4*n+4)-b**(4*n+4), (a**4-b**4)*(n+1)*(a*b)**(2*n))


def cap(q, beta, h):
    best = []
    for k in range(1, 25):
        t = charge(q, beta, 1, k, h)
        for n in itertools.count(1):
            num, den = ratio(n, k)
            if num >= den << t:
                x, y = ratio(n-1, k)
                assert x < y << t
                best.append((n-1, k))
                break
            assert n < 2048
    return min(best)


@lru_cache(None)
def log_power(n, k, d):
    a, b = ratio(n, k)
    a, b = a**d, b**d
    t = a.bit_length()-b.bit_length()
    t -= int(a < b << t)
    assert b << t <= a < b << (t+1)
    return t


def cases():
    # Analytic free products including odd and even labels.
    yield (0, '0', 8, 32, 0, 4, 4, 0, 0, 0), [0]*5
    yield (0, '0', 17, 64, 0, 6, 6, 0, 0, 0), [0]*7
    for q, beta in ROWS:
        old, k0 = cap(q, beta, 0)
        j, k1 = cap(q, beta, 1)
        assert old <= j <= 512
        for m in range(8, 129):
            if q**3 % m:
                continue
            for d in (32, 64, 96):
                for k in range(1, 25):
                    h = charge(q, beta, m, k, 1)
                    scores = [log_power(n, k, d)//h for n in range(j+1)]
                    assert scores == sorted(scores) and scores[0] == 0
                    yield (q, beta, m, d, k, old, j, k0, k1, h), scores


def rectangles(j):
    return (j+1)*(j+2)*(2*j+3)//6


def primes():
    for a in range(2147483647, 2**30, -2):
        if all(a % j for j in range(3, math.isqrt(a)+1, 2)):
            yield a


def produce():
    pool = []
    it = primes()
    groups, lanes = [], []
    with open('schedule.txt', 'w') as f:
        for ix, (info, c) in enumerate(cases()):
            print(*info, *c, file=f)
            _, _, m, d, _, _, j, _, _, _ = info
            vec = [0]*192
            for n, cost in enumerate(c):
                if cost < d:
                    vec[96*(n % 2)+cost] += (n+1)**2
            assert 0 < sum(vec) <= rectangles(j) < 2**30
            groups.append(struct.pack('<194I', m, d, *vec))
            bound = rectangles(j)**m
            product = 1
            for i in itertools.count():
                if product > bound:
                    break
                if i == len(pool):
                    pool.append(next(it))
                lanes.append(struct.pack('<II', ix, pool[i]))
                product *= pool[i]
    with open('input.bin', 'wb') as f:
        f.write(struct.pack('<8sII', b'R428BUD1', len(groups), len(lanes)))
        f.writelines(groups)
        f.writelines(lanes)
    print('groups', len(groups), 'channels', len(lanes), 'prime pool', len(pool))


if __name__ == '__main__':
    produce()
