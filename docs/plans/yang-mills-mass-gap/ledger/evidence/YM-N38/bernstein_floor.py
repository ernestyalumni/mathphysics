"""Bernstein minorant and exact SU(2) fusion for the three radial chord terms."""
from fractions import Fraction as F
from math import comb, factorial
import all_spin as spin
from radial import power_floor

DEGREE = 12

def node_lower(i,b):
    square = b*b*i/DEGREE
    val = sum(square**k/(factorial(k)*factorial(k+1)) for k in range(17))
    y = (val-1)/(val+1)
    bound = 2*sum(y**(2*k+1)/(2*k+1) for k in range(24))
    return F((bound*10**12).__floor__(),10**12)

def linear_times(polynomial,sign):
    # t=(2+chi_1)/4 or 1-t=(2-chi_1)/4; chi_1*chi_j=chi_(j+1)+chi_(j-1).
    out = [F(0)]*(len(polynomial)+1)
    for n,c in enumerate(polynomial):
        out[n] += c/2
        out[n+1] += sign*c/4
        if n:
            out[n-1] += sign*c/4
    return out

def bernstein(b):
    total = [F(0)]*(DEGREE+1)
    for i in range(DEGREE+1):
        poly = [node_lower(i,b)*comb(DEGREE,i)]
        for j in range(DEGREE):
            poly = linear_times(poly,1 if j<i else -1)
        total = [a+c for a,c in zip(total,poly)]
    return total

def main():
    spin.CAP = 7
    records = spin.coefficients()
    print("nonconstant_through_cap",len(records))
    for b in spin.BETA:
        zl,zh = spin.scaled_bessel(0,b/2)
        z2l,z2h = spin.scaled_bessel(0,b)
        a = [spin.UNIT]+[spin.ceiling(spin.UNIT*spin.scaled_bessel(n,b/2)[1]/zl)
                         for n in range(1,DEGREE+1)]
        c = bernstein(b)
        ell = max(F(0),3*(c[0]-sum(abs(c[n])*(n+1)*F(a[n],spin.UNIT)**2
                                   for n in range(1,DEGREE+1))))
        floor = sum(ell**k/factorial(k) for k in range(21))/zh**6
        exponent = 3*(1-F(a[1],spin.UNIT)**2)/2
        prior_floor = power_floor(z2l,(256*exponent).__floor__())/zh**6
        e,tail = spin.envelope(records,a[:spin.CAP+1],b/2,1)
        lo = max(floor,prior_floor,1-e)
        hi = min(1+e,(z2h/zl**2)**3)
        tv = F(spin.ceiling(spin.UNIT*spin.ratio_bound(lo,hi)),spin.UNIT)
        passes = [d for d in spin.STRIDES if 3*tv**(2*d)<=1]
        print(b,"floor_lower",F((floor*10**9).__floor__(),10**9),"hi_upper",
              spin.upper_string(hi),"tail_upper",spin.upper_string(tail),
              "tv_upper",spin.upper_string(tv),"passing_strides",*passes)

if __name__=="__main__":
    main()
