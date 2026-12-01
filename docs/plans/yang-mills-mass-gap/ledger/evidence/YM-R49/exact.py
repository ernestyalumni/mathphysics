"""Certified finite checks of the two-boundary coarse-purity upper bound."""
from itertools import product
from math import isqrt
from fractions import Fraction as F

def check(A, left, right):
    n=len(A)
    Z=sum(v*v for row in A for v in row)
    P=F(sum(sum(A[i][j]*A[k][j] for j in range(n))**2 for i in range(n) for k in range(n)),Z*Z)
    weights=[[sum(A[i][j]**2 for i,j in product(range(n),repeat=2) if left[i]==a and right[j]==b)
              for b in (0,1)] for a in (0,1)]
    den=1<<40
    # A lower bound on the proposed upper certificate suffices in strict cases.
    def lower(a,b):
        return F(isqrt(a*b*den**2),den)
    lo=sum(sum(lower(weights[i][j],weights[k][j]) for j in (0,1))**2 for i,k in product((0,1),repeat=2))/Z**2
    assert P<=lo
    return P,lo

for a,b in ((1,1),(2,1),(3,1),(5,1)):
    P,lo=check([[a,b],[b,a]],[0,1],[0,1])
    r=F(a*a-b*b,a*a+b*b)
    assert P==lo==1-r*r/2
    print("binary",a,b,"purity",P)
X=[[2,1,3],[1,5,2],[4,2,1],[3,3,4]]
A=[[sum(q*r for q,r in zip(x,y)) for y in X] for x in X]
bins=[b for b in product((0,1),repeat=4) if b[0]==0 and 1 in b]
for left,right in product(bins,repeat=2):
    exact,lo=check(A,left,right)
    assert exact<lo
print(len(bins)**2,"nontrivial lumping pairs on a positive Gram matrix; strict certificates in all cases")
