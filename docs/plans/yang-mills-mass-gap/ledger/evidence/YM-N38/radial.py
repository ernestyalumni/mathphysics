"""Directed lower roundings of the Jensen floor; imports frozen all-spin bounds."""
from fractions import Fraction as F
from all_spin import (BETA, STRIDES, UNIT, ceiling, coefficients, envelope,
                      ratio_bound, scaled_bessel, upper_string)

def power_floor(value,k):
    scale = 10**12
    # The physical exponent is at most 3/2; value>=1.
    lo,hi = scale,ceiling(scale*value**2)+1
    right = value.numerator**k*scale**256
    weight = value.denominator**k
    while hi-lo>1:
        mid = (hi+lo)//2
        if mid**256*weight<=right:
            lo = mid
        else:
            hi = mid
    return F(lo,scale)

def main():
    rows = coefficients()
    for b in BETA:
        x = b/2
        zl,zu = scaled_bessel(0,x)
        double_lo,double_hi = scaled_bessel(0,b)
        a = [UNIT]+[ceiling(UNIT*scaled_bessel(n,x)[1]/zl) for n in range(1,6)]
        exponent = 3*(1-F(a[1],UNIT)**2)/2
        k = (256*exponent).__floor__()
        floor = power_floor(double_lo,k)/zu**6
        e,_ = envelope(rows,a,x,1)
        lo,hi = max(1-e,floor),min(1+e,(double_hi/zl**2)**3)
        tv = F(ceiling(UNIT*ratio_bound(lo,hi)),UNIT)
        passes = [d for d in STRIDES if 3*tv**(2*d)<=1]
        print(b,k,"floor_lower",F((floor*10**9).__floor__(),10**9),
              "tv_upper",upper_string(tv),"passing_strides",*passes)
if __name__=="__main__":
    main()
