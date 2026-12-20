#!/usr/bin/env python3
"""Directed dyadic S^3 moments for normalized exp(s q_0) weight."""
import csv
from fractions import Fraction as F
from itertools import product
from math import factorial,prod
import sys

GRID=("0","3/10","1","2","11949/5000")
SCALE=2**80
EXPS=tuple(a for a in product(range(5),repeat=4) if sum(a)<=4)


def haar(a):
    if any(n%2 for n in a):
        return F(0)
    degrees=[n//2 for n in a]
    numerator=prod(prod(F(2*k+1,2) for k in range(n)) for n in degrees)
    return F(numerator)/prod(range(2,2+sum(degrees)))


def partial(a,s):
    return sum((s**k/factorial(k)*haar((a[0]+k,*a[1:])) for k in range(a[0]%2,65,2)),F(0))


def floor(x):
    return x.numerator//x.denominator


def ceil(x):
    return -((-x.numerator)//x.denominator)


def bounds(a,s,z,remainder):
    if any(n%2 for n in a[1:]):
        return 0,0
    if not sum(a):
        return SCALE,SCALE
    if not s:
        x=haar(a)*SCALE
        return floor(x),ceil(x)
    lower=partial(a,s)
    lo=lower/(z+remainder)
    hi=min(F(1),(lower+remainder)/z)
    assert 0<=lo<=hi<=1
    return floor(SCALE*lo),ceil(SCALE*hi)


def main():
    writer=csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(("s","exponent","lo_int","hi_int"))
    for label in GRID:
        s=F(label)
        z=partial((0,0,0,0),s)
        remainder=s**65/factorial(65)/(1-s/66)
        assert z>0 and remainder>=0
        for a in EXPS:
            lo,hi=bounds(a,s,z,remainder)
            assert 0<=lo<=hi<=SCALE
            writer.writerow((label,"".join(map(str,a)),lo,hi))


if __name__=="__main__":
    main()
