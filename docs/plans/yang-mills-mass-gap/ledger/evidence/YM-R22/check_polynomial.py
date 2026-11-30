"""Positive SU(2) character truncation and directed sheet controls (standard library)."""
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from math import factorial


def positive_series(term, ratio):
    """Positive decreasing step ratios give a geometric bound on all omitted terms."""
    total = term
    j = 0
    while True:
        r = ratio(j)
        if r < 1:
            tail = term * r / (1 - r)
            if tail < Q(1, 10**65):
                return total, total + tail
        term *= r
        total += term
        j += 1


def exp_bounds(x):
    return positive_series(Q(1), lambda j: x / (j+1))


def fraction_retained(mu, m):
    return sum(mu**j / factorial(j) for j in range(m+1)) / exp_bounds(mu)[1]


def finite_eigenvalues(beta, m):
    # Multiply the preceding character polynomial by 1+chi_2/2.
    power = {1: Q(1)}
    coeff = defaultdict(Q)
    for j in range(m+1):
        for d, value in power.items():
            coeff[d] += beta**j * value / factorial(j)
        following = defaultdict(Q, power)
        for d, value in power.items():
            following[d+1] += value/2
            if d > 1:
                following[d-1] += value/2
        power = following
    return [coeff[d]/d for d in range(1, m+2)]


def sheet_bounds(beta, area, cutoff=42):
    """Unshifted spatial Haar normalization; plaquette weight exp(beta*(1+a))."""
    x = beta/2
    e_lo,e_hi = exp_bounds(beta)
    sums = [Q(0), Q(0)]
    for d in range(1, cutoff+1):
        lo, hi = positive_series(x**(d-1)/factorial(d),
                                 lambda j: x*x/((j+1)*(d+j+1)))
        sums[0] += (lo*e_lo)**area
        sums[1] += (hi*e_hi)**area
    # I_d(beta)/(beta/2) <= x^(d-1) exp(x^2)/d!.
    _, pref = exp_bounds(x*x)
    first = e_hi * pref * x**cutoff / factorial(cutoff+1)
    ratio = (x/(cutoff+2))**area
    assert ratio < 1
    return sums[0], sums[1] + first**area/(1-ratio)


def log_string(v):
    with localcontext() as ctx:
        ctx.prec = 36
        return str((Decimal(v.numerator)/Decimal(v.denominator)).ln().quantize(Decimal('1e-14')))


def main():
    print('beta\tm\tfinite_kappa\treference_kappa_low\treference_kappa_high')
    for beta in (Q(12,5),Q(4)):
        a, b = sheet_bounds(beta,8)
        u, v = sheet_bounds(beta,16)
        lo, hi = a*a/v, b*b/u
        for m in (1,3,7,15,31):
            c = fraction_retained(2*beta,m)
            eig = finite_eigenvalues(beta,m)
            z8,z16 = (sum(y**p for y in eig) for p in (8,16))
            # Use the tighter ends of independent enclosures on each side.
            assert c**8*b <= z8 <= a and c**16*v <= z16 <= u
            ratio = z8*z8/z16
            assert c**16*hi <= ratio <= lo/c**16
            print(beta, m, log_string(ratio), log_string(lo), log_string(hi),sep='\t')
    print('n\tbeta\tfirst_sufficient_order')
    for n,beta in ((4,Q('2.04')),(6,Q('2.27')),(8,Q('2.37')),(16,Q('2.6')),(32,Q(3)),(64,Q(4))):
        for m in range(128):
            if 1-fraction_retained(2*beta,m) <= Q(1,69120*n**4):
                print(n,beta,m,sep='\t')
                break
        else:
            raise ArithmeticError('order not located')


if __name__ == '__main__':
    main()
