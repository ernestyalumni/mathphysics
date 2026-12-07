"""Directed rational enclosures for the explicit SU(2) column response."""
from fractions import Fraction as Q
from math import factorial


def bessel(order, x, terms=24):
    term = (x / 2)**order / factorial(order)
    total = term
    for k in range(1, terms):
        term *= (x / 2)**2 / (k * (k + order))
        total += term
    ratio = (x / 2)**2 / (terms * (terms + order))
    assert ratio < 1
    return total, total + term * ratio / (1 - ratio)


def atan_inv(q, pairs=12):
    total = sum(((-1)**k * Q(1, (2*k+1) * q**(2*k+1)) for k in range(2*pairs)), Q(0))
    return total, total + Q(1, (4*pairs+1) * q**(4*pairs+1))


def pi_bounds():
    a, b = atan_inv(5)
    c, d = atan_inv(239)
    return 16*a-4*d, 16*b-4*c


def normalized(order, x):
    a, b = bessel(order, x)
    c, d = bessel(1, x)
    return a/d, b/c


def integrated_row(s, t, last=12):
    """Even-d terms decrease. Use the last pair of alternating partial sums."""
    lo, hi = Q(0), Q(0)
    def term(d):
        sl, su = normalized(d, s)
        tl, tu = normalized(d, t)
        prefactor = Q(d*d, d*d - 1)
        return (prefactor * sl * (1+tl)/(1-tl),
                prefactor * su * (1+tu)/(1-tu))
    for d in range(2, last+1, 2):
        l, u = term(d)
        if d % 4:
            lo += l
            hi += u
        else:
            lo -= u
            hi -= l
    assert last % 4 == 0
    _, next_upper = term(last+2)
    pi_low, pi_high = pi_bounds()
    return 48*lo/pi_high, 48*(hi+next_upper)/pi_low


def cone_row(s, t):
    _, z = bessel(1, s)
    r, _ = normalized(2, t)
    _, pi = pi_bounds()
    return 12 * (4/(3*pi)) * s / (2*z/s) * (1+r)/(1-r)


def show(a, b, digits=9):
    scale = 10**digits
    def decimal(z):
        return f'{z//scale}.{z%scale:0{digits}d}'
    return f'[{decimal(a.numerator*scale//a.denominator)}, {decimal(-(-b.numerator*scale//b.denominator))}]'


if __name__ == '__main__':
    for x in ['0.16', '0.168', '0.17', '0.18', '0.1805', '0.181', '0.19', '1', '3']:
        s = Q(x)
        lo, hi = integrated_row(s, s)
        print(f'beta={s}: twelve-column response {show(lo, hi)}')
    # The note proves strict isotropic monotonicity for this explicit family.
    # Other conditional boundaries may obstruct the comparison at smaller beta.
    a, b = Q(17, 100), Q(18, 100)
    assert integrated_row(a, a)[1] < 1 < integrated_row(b, b)[0]
    for _ in range(23):
        mid = (a+b)/2
        lo, hi = integrated_row(mid, mid)
        if hi < 1:
            a = mid
        else:
            assert lo > 1
            b = mid
    print('isotropic example crossing', show(a, b))
    s = Q(181, 1000)
    lower = cone_row(s, s)
    print('elementary cone lower at 0.181', show(lower, lower))
    assert lower > 1
    def transport_row(x):
        rlo,rhi=normalized(2,x)
        return 3*x*(1+rlo)/(1-rlo), 3*x*(1+rhi)/(1-rhi)
    a,b=Q(1,4),Q(1,3)
    assert transport_row(a)[1]<1<transport_row(b)[0]
    for _ in range(29):
        mid=(a+b)/2
        lo,hi=transport_row(mid)
        if hi<1: a=mid
        else:
            assert lo>1
            b=mid
    print('W1 linear-readout isotropic crossing',show(a,b))
