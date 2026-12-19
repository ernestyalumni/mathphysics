#!/usr/bin/env python3
"""Exact Hamilton basis products contracted against weighted Haar moments."""
import argparse
import csv
from fractions import Fraction as F
from itertools import product
from math import prod

BETAS=(F(0),F(1,10),F(1,2),F(1),F(11949,5000))
LOOPS=((),((0,1),),((1,1),),((0,1),(1,-1)),((2,1),),
       ((0,-1),(2,-1)),((1,-1),(2,1)),((0,-1),(2,-1),(1,1)))
LENGTHS=(0,4,4,6,4,6,6,6)


def hamilton_unit(a,b):
    if a==0:
        return b,1
    if b==0:
        return a,1
    if a==b:
        return 0,-1
    return 6-a-b,1 if (a,b) in ((1,2),(2,3),(3,1)) else -1


def expand(loop):
    if not loop:
        return [((-1,-1,-1),1)]
    result=[]
    for choices in product(range(4),repeat=len(loop)):
        unit,sign=0,1
        idx=[-1]*3
        for (chord,orientation),component in zip(loop,choices):
            idx[chord]=component
            if orientation==-1 and component!=0:
                sign=-sign
            unit,local=hamilton_unit(unit,component)
            sign*=local
        if unit==0:
            result.append((tuple(idx),2*sign))
    return result


def gram(beta):
    a,b=1+beta/2,beta/2
    Z=a*a+b*b/4
    m=a*b/2
    m00=a*a/4+b*b/8
    mii=a*a/4+b*b/24
    moments={(-1,-1):Z,(-1,0):m,(0,-1):m,(0,0):m00}
    moments.update({(i,i):mii for i in (1,2,3)})
    features=list(map(expand,LOOPS))
    return [[sum(c*d*prod(moments.get((i,j),F(0)) for i,j in zip(x,y))
                 for x,c in u for y,d in v)
             for v in features] for u in features]


def positive(matrix):
    a=[row[:] for row in matrix]
    assert all(a[i][j]==a[j][i] for i in range(len(a)) for j in range(len(a)))
    while a:
        if a[0][0]<=0:
            return False
        a=[[a[i][j]-a[i][0]*a[0][j]/a[0][0] for j in range(1,len(a))]
           for i in range(1,len(a))]
    return True


def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--gram",required=True)
    parser.add_argument("--trace",required=True)
    args=parser.parse_args()
    with open(args.gram,"w",newline="") as gs,open(args.trace,"w",newline="") as ts:
        gw,tw=csv.writer(gs,lineterminator="\n"),csv.writer(ts,lineterminator="\n")
        gw.writerow(("beta","i","j","S"))
        tw.writerow(("beta","p","trace"))
        for beta in BETAS:
            S=gram(beta)
            assert positive(S)
            if beta==0:
                assert S==[[F(int(i==j)) for j in range(8)] for i in range(8)]
            for i,row in enumerate(S):
                for j,v in enumerate(row):
                    gw.writerow((beta,i,j,v))
            a=beta/(4*(1+beta))
            M=[[a**LENGTHS[i]*S[i][j] for j in range(8)] for i in range(8)]
            power=M
            for p in range(1,7):
                if p in (1,2,4,6):
                    value=sum(power[i][i] for i in range(8))
                    assert value>0 and (beta!=0 or value==1)
                    tw.writerow((beta,p,value))
                if p<6:
                    power=mm(power,M)


if __name__=="__main__":
    main()
