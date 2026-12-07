from fractions import Fraction as F
from math import prod

def recurrence(qs, limit):
    coeff = [F(1)]
    powers = [sum(q**k for q in qs) for k in range(limit+2)]
    for k in range(1,limit+2):
        coeff.append(sum(powers[j]*coeff[k-j] for j in range(1,k+1))/k)
    val = (1+sum((coeff[k]-coeff[k+1])**2 for k in range(limit+1)))/2
    scalar = 1/prod(1-q for q in qs)
    radius = F(2)
    major = 1/prod(1-radius*q for q in qs)
    tail = major**2*(1+1/radius)**2 * radius**(-2*(limit+1))/(1-radius**-2)/2
    return scalar*val, scalar*(val+tail)

for qs,exact in [([],F(1)),([F(1,4)],F(16,15)),([F(1,4),F(1,8)],F(1)/(F(15,16)*F(31,32)*F(63,64)))]:
    lo,hi=recurrence(qs,32)
    assert lo <= exact <= hi and hi-lo<F(1,10**16)
    print('oscillators',len(qs),'exact',exact,'width_lt_1e-16',hi-lo<F(1,10**16),flush=True)
