#!/usr/bin/env python3
"""Independent exact quadratic-field check of 120-node degree-eleven cubature."""
from fractions import Fraction as F
from itertools import product,permutations
from math import prod

# Pair (a,b) represents a+b sqrt(5).
ZERO=(F(0),F(0))
ONE=(F(1),F(0))


def add(u,v):
    return u[0]+v[0],u[1]+v[1]


def multiply(u,v):
    a,b=u
    c,d=v
    return a*c+5*b*d,a*d+b*c


def scale(u,a):
    return a*u[0],a*u[1]


def power(u,n):
    out=ONE
    for _ in range(n):
        out=multiply(out,u)
    return out


def points():
    for i in range(4):
        for sign in (-1,1):
            yield tuple(scale(ONE,sign) if j==i else ZERO for j in range(4))
    for signs in product((-1,1),repeat=4):
        yield tuple(scale(ONE,F(s,2)) for s in signs)
    base=(ZERO,(F(1,2),F(0)),(F(1,4),F(1,4)),(F(-1,4),F(1,4)))
    for permutation in permutations(range(4)):
        inversions=sum(permutation[i]>permutation[j] for i in range(4) for j in range(i+1,4))
        if inversions%2:
            continue
        for signs in product((-1,1),repeat=3):
            signed=(ZERO,*(scale(q,F(s)) for q,s in zip(base[1:],signs)))
            yield tuple(signed[i] for i in permutation)


def haar(exponents):
    if any(e%2 for e in exponents):
        return ZERO
    powers=[e//2 for e in exponents]
    numerator=prod(prod(F(2*k+1,2) for k in range(n)) for n in powers)
    denominator=prod(range(2,2+sum(powers)))
    return F(numerator,denominator),F(0)


def main():
    nodes=list(points())
    assert len(nodes)==len(set(nodes))==120
    for u in nodes:
        norm=ZERO
        for x in u:
            norm=add(norm,multiply(x,x))
        assert norm==ONE
    table=[[[power(x,k) for k in range(12)] for x in node] for node in nodes]
    count=0
    for exponent in product(range(12),repeat=4):
        if sum(exponent)>11:
            continue
        value=ZERO
        for node in table:
            term=ONE
            for coordinate,k in enumerate(exponent):
                term=multiply(term,node[coordinate][k])
            value=add(value,term)
        assert scale(value,F(1,120))==haar(exponent),exponent
        count+=1
    assert count==1365
    print("120 distinct normalized nodes; exact equality on all 1365 monomials through degree eleven")


if __name__=="__main__":
    main()
