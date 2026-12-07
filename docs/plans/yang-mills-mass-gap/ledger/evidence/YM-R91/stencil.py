"""Exact periodic-correlation and spectral-window controls; all entries are rational."""
from fractions import Fraction as F
from itertools import product

def four(values,q):
    a,b,c,d = values
    return q*a-(2*q+1)*b+(q+2)*c-d

def p(q,x): return (q-x)*(1-x)**2

def thermal(weights,A,m,k):
    z=sum(w**m for w in weights)
    return sum(weights[i]**(m-k)*weights[j]**k*A[j][i]**2
               for i,j in product(range(len(A)),repeat=2))/z

def directed(weights,A,m,s,q):
    z=sum(w**m for w in weights)
    f=b=F(0)
    for i,j in product(range(len(A)), repeat=2):
        if weights[i]<=weights[j]: continue
        x=weights[j]/weights[i]
        f+=weights[i]**m/z * A[j][i]**2 * x**s * p(q,x)
        b-=weights[i]**m/z * A[i][j]**2 * x**(m-s-3)*(1-q*x)*(1-x)**2
    return f,b

def main():
    w=[F(1),F(3,4),F(1,5),F(1,5)]
    a=[[0,2,-1,3],[1,1,0,3],[2,1,-2,4],[4,-2,1,1]]
    q=F(3,5)
    for m,s in [(9,2),(17,4),(40,6)]:
        measured=four([thermal(w,a,m,s+j) for j in range(4)],q)
        f,b=directed(w,a,m,s,q)
        assert measured==f+b and b<0
        print("directed periodic trace",m,s,"exact agreement, backward sign negative")
    q=F(1,5); w=[F(1),q]; a=[[0,1],[1,0]]
    f,b=directed(w,a,9,2,q)
    assert f==0 and b<0
    print("saturated true gap, finite-period stencil",f+b)
    q=F(1,2)
    fast=p(q,F(1,5)); slow=p(q,F(4,5))
    assert fast+slow>0 and 4*slow<0
    print("two basis diagonals",fast+slow,"sum-vector form",4*slow)
    # C(s)=integral_0^1 x^s (1-x) dx. Its local decay is quadratic.
    C=lambda s:F(1,(s+1)*(s+2))
    delta=lambda s:C(s)-2*C(s+1)+C(s+2)
    for s in [0,2,10,100]:
        assert delta(s+1)/delta(s)==F(s+1,s+5)
    print("inverse-square massless control, difference ratio at 100",delta(101)/delta(100))
if __name__=="__main__": main()
