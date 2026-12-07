"""Exact rational enclosures for finite Wilson spectra and four-time plaquette tests."""
from fractions import Fraction as F
from itertools import product
from math import factorial, isqrt


def exp_hi(x, n=20):
    return (sum(x**j / factorial(j) for j in range(n+1))
            + x**(n+1)/factorial(n+1)/(1-x/(n+2)))


def bessel(d, n=12):
    # I_d(1). Positive terms; the ratios decrease.
    lo = sum(F(1, 2**(2*j+d)*factorial(j)*factorial(j+d)) for j in range(n+1))
    first = F(1, 2**(2*(n+1)+d)*factorial(n+1)*factorial(n+1+d))
    return lo, lo + first/(1-F(1,4*(n+2)*(n+2+d)))


def outward(lo, hi, size=10**15):
    return F(lo*size//1,size), F(-((-hi*size)//1),size)


def multiplicity(ds):
    return sum(abs(i-j) <= k <= i+j for i,j,k in product(*(range(d) for d in ds)))


def electric_traces():
    last = 8
    numer = [bessel(d) for d in range(1,last+1)]
    den = numer[0]
    rho = [outward(lo/den[1], hi/den[0]) for lo,hi in numer]
    rho[0] = F(1), F(1)
    vl, vh = rho[2]
    q = F(1,50)
    # Lower bound on the signed polynomial diagnostic, separating its two atoms.
    cross = (F(1,8)*(q-vh)*(1-vl)**2
             + F(7,48)*(q-vh**2)*(1-vh**2)**2)
    assert q < vl and vh**2 < q and cross > F(46,100000)
    assert multiplicity((3,3,1)) == 3
    print('electric beta=1 rho2, rho3',float(rho[1][0]),float(vl))
    print('four-time plaquette form lower at q=1/50',float(cross))
    for t in (2,4):
        w = F(1,4)**t
        all_d = 1/(1-w)**2
        omitted = w**last*((last+1)/(1-w)+w/(1-w)**2)
        tail = 3*omitted*all_d**2
        full = [F(0), F(0)]
        neutral = [F(0), F(0)]
        for ds in product(range(1,last+1),repeat=3):
            count = multiplicity(ds)
            for side in (0,1):
                term = count*(rho[ds[0]-1][side]*rho[ds[1]-1][side]
                              *rho[ds[2]-1][side])**t
                full[side] += term
                if all(d % 2 for d in ds):
                    neutral[side] += term
        for name,pair in [('full',full),('neutral',neutral)]:
            lo,hi = outward(pair[0],pair[1]+tail,10**8)
            assert hi-lo < F(1,10**6)
            print('t',t,name,'trace in',f'[{float(lo):.8f},{float(hi):.8f}]')


def active_examples():
    # The exact pair transfer has even eigenvalues (50±2 sqrt(481))/81.
    k = 10**12
    r = isqrt(481*k*k)
    lo,hi = F(r,k),F(r+1,k)
    assert lo*lo < 481 < hi*hi
    neutral = (50-2*lo)/(50+2*lo)
    charge = 72/(50+2*hi)
    assert neutral < F(66,1000) < F(1,8) < F(767,1000) < charge
    print('isotropic Z2 w=1/3', 'neutral upper',float(neutral),
          'charged lower',float(charge))
    n = exp_hi(F(9,8))/96
    odd = 1/(8*exp_hi(F(29,32)))
    assert n < F(33,1000) < F(1,25) < F(1,20) < odd
    assert exp_hi(F(7,4)) < 6
    print('isotropic SU2 beta=1/2','neutral upper',float(n),'charged lower',float(odd))
    print('isotropic SU2 beta=1 ordering factor lower',float(6/exp_hi(F(7,4))))


if __name__ == '__main__':
    electric_traces()
    active_examples()
    print('PASS')
