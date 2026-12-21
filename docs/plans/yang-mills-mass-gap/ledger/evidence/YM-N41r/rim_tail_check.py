"""Independent positive character pair sums with the frozen Qwen-assisted ratio."""
from fractions import Fraction as F
from math import factorial,isqrt
from itertools import combinations_with_replacement
import csv
import sys

from qwen_bounds import alpha

Q=2**80
x=F(11949,10000)


def upper_grid(v):
    scaled=v*Q
    return F(-(-scaled.numerator//scaled.denominator),Q)


def lower_grid(v):
    return F((v*Q).numerator//(v*Q).denominator,Q)


def sqrt_hi(v):
    scaled=v*Q*Q
    target=-(-scaled.numerator//scaled.denominator)
    root=isqrt(target)
    return F(root+(root*root<target),Q)


def pair_interval(coeffs,a,b,include_tail):
    if a>b:
        return F(0),F(0)
    low=F(0)
    high=F(0)
    for n,m in combinations_with_replacement(range(a,b+1),2):
        weight=1 if n==m else 2
        coeff_n_lo,coeff_n_hi=coeffs[n]
        coeff_m_lo,coeff_m_hi=coeffs[m]
        coupled=range(abs(n-m),n+m+1,2)
        moment_lo=sum((i+1)*coeffs[i][0] for i in coupled)
        moment_hi=sum((i+1)*coeffs[i][1] for i in coupled)
        multiplier=weight*(n+1)*(m+1)
        low+=multiplier*coeff_n_lo**2*coeff_m_lo**2*moment_lo
        high+=multiplier*coeff_n_hi**2*coeff_m_hi**2*moment_hi
    if include_tail:
        S=sum((j+1)**2*coeffs[j][1]**2 for j in range(a,b+1))
        U=(x**(2*(b+1))/factorial(b+1)**2)/(1-(x/(b+2))**2)
        high+=2*S*U+U**2
    return low,high


def run(path):
    coeffs=[]
    for n in range(21):
        lo,hi=alpha(n,x,48) if n else (F(1),F(1))
        coeffs.append((lower_grid(lo),upper_grid(hi)))
    Llo,Lhi=pair_interval(coeffs,0,10,True)
    L=sqrt_hi(Lhi)
    previous=None
    cols=["cap","L2_lo","L2_hi","LK2_lo","LK2_hi","delta2_lo","delta2_hi","loss_hi"]
    with open(path,"x",newline="") as file:
        writer=csv.DictWriter(file,fieldnames=cols)
        writer.writeheader()
        for K in (2,3,4,5):
            lklo,lkhi=pair_interval(coeffs,0,K,False)
            dlo,dhi=pair_interval(coeffs,K+1,10,True)
            loss=6*sqrt_hi(dhi)*L**5
            assert previous is None or loss<previous
            previous=loss
            writer.writerow(dict(cap=K,L2_lo=Llo,L2_hi=Lhi,LK2_lo=lklo,
                                 LK2_hi=lkhi,delta2_lo=dlo,delta2_hi=dhi,
                                 loss_hi=loss))


if __name__=="__main__":
    run(sys.argv[1])
