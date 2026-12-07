"""Signed shared and disjoint sheet correlations at small coupling."""
from fractions import Fraction as F
from math import comb,factorial
from haar_moments import inputs

mom=[inputs(n) for n in range(5)]
coeff=[]
for n in range(len(mom)):
    row=[]
    for s in (0,1,2,3,4):
        flips=s if s<4 else 2
        v=sum(comb(n,j)*(2*flips)**(n-j)*2**j*mom[j][s] for j in range(n+1))
        row.append((-1)**n*v/factorial(n))
    coeff.append(row)
for s in (2,4):
    d=[sum(coeff[j][s]*coeff[n-j][0]-coeff[j][1]*coeff[n-j][1] for j in range(n+1)) for n in range(len(mom))]
    print('I_s I0 - I1^2 at s',s,'coefficients through degree 4',*(str(x) for x in d))
