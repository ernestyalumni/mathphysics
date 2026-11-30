"""Directed enclosures for toroidal SU(2) character sums at fixed physical area."""
from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR, localcontext
from math import factorial


def bessel_bounds(k, numerator, denominator):
    # beta=numerator/denominator. Every term is positive and the ratios between
    # successive terms decrease strictly with the series index.
    answers = []
    for rounding in [ROUND_FLOOR, ROUND_CEILING]:
        with localcontext() as c:
            c.prec = 65
            c.rounding = rounding
            half = D(numerator)/(2*denominator)
            term = half**k/factorial(k)
            partial = term
            j = 0
            while True:
                j += 1
                ratio = half**2/(j*(j+k))
                term *= ratio
                if ratio < D('0.5') and term < D('1e-57')*partial:
                    if rounding == ROUND_CEILING:
                        partial += 2*term
                    break
                partial += term
            answers.append(partial)
    return answers


def partition_bounds(bessel, area, max_ratio):
    answers = []
    for high, rounding in enumerate([ROUND_FLOOR, ROUND_CEILING]):
        with localcontext() as c:
            c.prec = 60
            c.rounding = rounding
            partial = D(1)
            for label in range(1,len(bessel)):
                ratio = bessel[label][high]/bessel[0][1-high]
                partial += ratio**area
            if high:
                partial += max_ratio**len(bessel)/(1-max_ratio)
            answers.append(partial)
    return answers


def cell(n):
    bessel = [bessel_bounds(k,n*n,3) for k in range(1,13)]
    for previous,following in zip(bessel,bessel[1:]):
        assert previous[0] > following[1] > following[0] > 0
    q = D(1)/256
    single = partition_bounds(bessel,2*n*n,q)
    double = partition_bounds(bessel,4*n*n,q*q)
    result = []
    for high, rounding in enumerate([ROUND_FLOOR, ROUND_CEILING]):
        with localcontext() as c:
            c.prec = 55
            c.rounding = rounding
            f = c.next_plus if high else c.next_minus
            opposite = c.next_minus if high else c.next_plus
            cost = 2*f(c.ln(single[high])) - opposite(c.ln(double[1-high]))
            result.append((cost, (2*n)**2*cost))
    assert 0 < result[0][0] < result[1][0] < D(2)/255
    return result


if __name__=='__main__':
    print('n\tbeta\tsheet low\tsheet high\tstack low\tstack high')
    for n in (4,8,16,32,64):
        lo,hi = cell(n)
        print(n,f'{n*n}/3',lo[0],hi[0],lo[1],hi[1],sep='\t')
