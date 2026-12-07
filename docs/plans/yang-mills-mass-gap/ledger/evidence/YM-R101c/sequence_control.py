"""Positive finite-list correlations on the compact electric SU(2) lattice."""
from fractions import Fraction as Q
from math import exp, log

def bessel_series(d):
    term = total = Q(1)
    for j in range(1, 21):
        term /= 4 * j * (j + d)
        total += term
    ratio = Q(1, 4 * 21 * (21 + d))
    return total, total + term*ratio/(1-ratio)


def main():
    low1, high1 = bessel_series(1)
    low2, high2 = bessel_series(2)
    low, high = low2/(4*high1), high2/(4*low1)
    assert high-low < Q(1, 10**44)
    print("one-link ratio enclosure rounded outward:", int(low*10**10)/10**10, (1+int(high*10**10))/10**10)
    def term(n, degree):
        return low**(n*degree)*(1-high**degree), high**(n*degree)*(1-low**degree)
    def aggregate(n, include_winding):
        lo, hi = term(n,4)
        if include_winding:
            wlo, whi = term(n,2)
            return lo/4+wlo/8, hi/4+whi/8
        return lo/4, hi/4
    before = aggregate(15,False)
    after = aggregate(16,True)
    jump = after[0]/before[1]
    assert jump > 10**12
    print("one changing-list ratio at the first winding inclusion exceeds", int(jump))
    for n in (2,8,15,16,32,128,512):
        lo, hi = aggregate(n,n>=16)
        # Read the root in log space to retain the tiny long-time integrals.
        root = (log(lo.numerator)-log(lo.denominator))/n
        print(f"n={n:3d}  finite-list root={exp(root):.10f}")
    fast, slow = float(low**4), float(low**2)
    print(f"plaquette-only edge={fast:.10f}; full and eventual two-word edge={slow:.10f}")

if __name__ == '__main__':
    main()
