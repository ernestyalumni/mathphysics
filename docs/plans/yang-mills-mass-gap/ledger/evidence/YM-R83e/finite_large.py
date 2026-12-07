"""One temporal sheet: rigorous large-beta enclosure of 64 times I1/J^3."""
from fractions import Fraction as F
from math import isqrt
from finite_results import show
from haar_nodes import cf

def root(v):
    b=10**70
    n=isqrt((v*b*b).__floor__())
    return F(n,b),F(n+1,b)

def rt_power(v):
    l,h=root(v)
    return v**4*l,v**4*h

def upperexp(x):
    from decimal import Decimal,localcontext
    with localcontext() as ctx:
        ctx.prec=90
        raw=(Decimal(x.numerator)/Decimal(x.denominator)).next_plus().exp().next_plus()
        return F(raw)

def bound(b,e,disjoint=False):
    k=1-e-2*e*e; lam=1+e+F(5,2)*e*e
    assert b>1 and 0<k and 0<e<1
    # G0=(2 beta)^(-9/2)*pi^(-3/2); bound inverse rigorously above.
    pi=F(cf.PI[1],cf.S)
    ginv=rt_power(2*b)[1]*pi*root(pi)[1]
    lo=(1-e*e)*max(F(0),1-18*upperexp(-2*b*lam*e*e/3))/rt_power(lam)[1]
    # On the larger-area half, S_D-2 >= S_1/3, and locally its
    # quartic term has the opposite sign.
    local_k = k-e*e/2 if disjoint else k
    outside = 3 if disjoint else 1
    assert local_k>0 and (not disjoint or (1-e*e)**3>e**4)
    hi=(1/((1-e*e)*rt_power(local_k)[0])+upperexp(-2*b*k*e*e/outside)*ginv)/(1-F(3,4*b))**3
    return lo,hi
if __name__=='__main__':
    for b,e in [(1000,F(1,5)),(10000,F(3,40)),(10**6,F(1,100)),(10**8,F(1,800))]:
        print('beta',b,'epsilon',e,'64 Z_1',show(bound(F(b),e),8))
    for b,e in [(10000,F(1,10)),(10**6,F(3,200)),(10**8,F(3,2000))]:
        print('beta',b,'epsilon',e,'32 exp(2 beta) Z_disjoint',show(bound(F(b),e,True),8))
