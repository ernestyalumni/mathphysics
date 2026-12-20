#!/usr/bin/env python3
"""Explicit rational N35D feature input for the N39 modular backend."""
import csv
from itertools import product
import sys

LOOPS=((),((0,1),),((1,1),),((0,1),(1,-1)),((2,1),),
       ((0,-1),(2,-1)),((1,-1),(2,1)),((0,-1),(2,-1),(1,1)))


def hamilton_unit(a,b):
    if a==0:
        return b,1
    if b==0:
        return a,1
    if a==b:
        return 0,-1
    return 6-a-b,1 if (a,b) in ((1,2),(2,3),(3,1)) else -1


def feature(loop):
    if not loop:
        return {"0"*12:1}
    result={}
    for choices in product(range(4),repeat=len(loop)):
        unit,sign=0,1
        exponent=[0]*12
        for (chord,orientation),component in zip(loop,choices):
            exponent[4*chord+component]+=1
            if orientation==-1 and component!=0:
                sign=-sign
            unit,local=hamilton_unit(unit,component)
            sign*=local
        if unit==0:
            key="".join(map(str,exponent))
            result[key]=result.get(key,0)+2*sign
    return {k:v for k,v in result.items() if v}


def main():
    writer=csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(("state","exponent","coef_real","coef_imag"))
    for state,loop in enumerate(LOOPS):
        for exp,value in sorted(feature(loop).items()):
            writer.writerow((state,exp,value,0))


if __name__=="__main__":
    main()
