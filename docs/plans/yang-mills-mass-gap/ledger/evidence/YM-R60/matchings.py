"""Check the length-two spatial matchings and rigorous SU(2) single-Haar series intervals."""
from fractions import Fraction as F
from itertools import product
from math import factorial

def b_bounds(x, k=12):
    # x^(2j)/(4^j j! (j+1)!), including j=0.
    term=F(1); value=term
    for j in range(1,k+1):
        term*=x*x/(4*j*(j+1))
        value+=term
    next_term=term*x*x/(4*(k+1)*(k+2))
    ratio=x*x/(4*(k+2)*(k+3))
    assert ratio<1
    return value,value+next_term/(1-ratio)

def exp_bounds(x,k=16):
    terms=[x**j/factorial(j) for j in range(k+2)]
    return sum(terms[:-1]),sum(terms[:-1])+terms[-1]/(1-x/(k+2))

def matchings():
    vertices=list(product(range(2),repeat=3))
    edges=set()
    for axis in range(3):
        for parity in range(2):
            used=set()
            for x in vertices:
                if x[axis]!=parity: continue
                y=list(x); y[axis]^=1; y=tuple(y)
                assert x!=y and x not in used and y not in used
                used.update((x,y)); edges.add((x,axis))
            assert used==set(vertices)
    assert len(edges)==24

if __name__=="__main__":
    matchings()
    low,high=exp_bounds(F(1,45))
    print("beta\t8th-power upper passes exp(1/45)\t8th-power lower exceeds exp(1/45)")
    for beta in (F(1,161),F(248,10000),F(249,10000),F(3,100)):
        b0,b1=b_bounds(6*beta)
        assert b1**8 < low or b0**8 > high
        print(beta,b1**8 < low,b0**8 > high,sep="\t")
