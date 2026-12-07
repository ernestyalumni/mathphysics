"""Create certified sin² bounds for the dimension-three toron integral."""
from fractions import Fraction as F
from math import factorial
import sys

N=int(sys.argv[1])
Q=1<<45

def atan(n):
    terms=[F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(26)]
    return sum(terms),sum(terms[:-1])
a,b=atan(5); c,d=atan(239)
pi_low,pi_high=16*a-4*d,16*b-4*c
# A fixed-point implementation makes thousands of input intervals inexpensive.
S=10**26
up=lambda x,y:-((-x)//y)
def pi_end(x,upper):
    return up(x.numerator*S,x.denominator) if upper else (x.numerator*S)//x.denominator
p=(pi_end(pi_low,False),pi_end(pi_high,True))
print(N,Q)
for k in range(N+1):
    if k==0 or k==N:
        val=0 if k==0 else Q
        print(val,val)
        continue
    lo,hi=p[0]*k//(2*N),up(p[1]*k,2*N)
    aa,bb=lo*lo//S,up(hi*hi,S)
    total_lo=total_hi=0
    for j in range(24):
        if j%2: total_lo,total_hi=total_lo-hi,total_hi-lo
        else: total_lo,total_hi=total_lo+lo,total_hi+hi
        divis=(2*j+2)*(2*j+3)*S
        lo,hi=lo*aa//divis,up(hi*bb,divis)
    total_lo,total_hi=max(0,total_lo-hi),min(S,total_hi+hi)
    print(total_lo**2*Q//S**2,up(total_hi**2*Q,S**2))
