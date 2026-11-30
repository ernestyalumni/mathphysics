"""Exact geometry and finite-spin controls for the Wilson heat cross ratio."""
from fractions import Fraction as F
from itertools import product
from math import prod


def edge(p,axis):
    return p,axis


def step(p,a,n):
    v=list(p)
    v[a]=(v[a]+1)%n
    return tuple(v)


def square(p,n):
    return [edge(p,0),edge(step(p,0,n),1),edge(step(p,1,n),0),edge(p,1)]


def flux(n):
    selected=[square((x,y,z),n) for x in range(0,n,2) for y in range(0,n,2) for z in range(n)]
    signed={f[0] for f in selected}
    used={e for f in selected for e in f}
    assert len(used)==4*len(selected)==n**3 and len(signed)==n**3//4
    assert all(prod(-1 if e in signed else 1 for e in f)==-1 for f in selected)
    return len(selected),len(used),3*n**3-len(used)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def finite_spin():
    spins=[tuple(sign*int(i==j) for j in range(4)) for i in range(4) for sign in (-1,1)]
    zplus=zminus=F(0)
    high=-4
    for a,b,c,d in product(spins,repeat=4):
        p=dot(a,b)+dot(c,b)+dot(c,d)
        plus,minus=p+dot(a,d),p-dot(a,d)
        assert minus<=0 or minus**2<=8
        high=max(high,minus)
        zplus+=F(2)**plus
        zminus+=F(2)**minus
    return zplus/len(spins)**4,zminus/len(spins)**4,high


if __name__=="__main__":
    print("side selected-squares disjoint-used-edges remaining-edges")
    for side in (4,6,8,10,16,32):
        print(side,*flux(side))
    plus,minus,high=finite_spin()
    assert plus>minus
    print("finite quaternion square at exp(beta)=2; partition plus, minus, max crossed score",plus,minus,high)
    print("normalized endpoint cross ratio for that finite square",(plus/minus)**2)
    cap=F(1,2)*F(1,16)*F(1,32)**2
    assert cap==F(1,32768)
    gap=F(1,4)-6*F(1,8)**2
    assert gap==F(5,32) and 128*gap-15==5
    print("Haar cap lower bound",cap,"energy margin per site",gap)
