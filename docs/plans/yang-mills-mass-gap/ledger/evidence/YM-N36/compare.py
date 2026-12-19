#!/usr/bin/env python3
"""Exact CRT validation against independently frozen N35D cubature oracle."""
import csv
from fractions import Fraction as F
from math import isqrt, prod
import json
import sys

PRIMES = (2147483647, 2147483629, 2147483587, 2147483579)
BETAS = (F(0), F(1,10), F(1,2), F(1), F(11949,5000))


def is_prime(p):
    return p > 2 and p % 2 == 1 and all(p % k for k in range(3, isqrt(p)+1, 2))


def reconstruct(values):
    x, accumulated = 0, 1
    for p in PRIMES:
        step = ((values[p] - x) * pow(accumulated, -1, p)) % p
        x += accumulated*step
        accumulated *= p
    return x if x <= accumulated//2 else x-accumulated


def main():
    with open(sys.argv[1], newline="") as stream:
        records=list(csv.DictReader(stream))
    assert len(records)==1280
    residues={}
    for row in records:
        key=(F(row["beta"]),int(row["i"]),int(row["j"]),int(row["prime"]))
        assert key not in residues
        r=int(row["residue"])
        assert key[0] in BETAS and 0<=key[1]<8 and 0<=key[2]<8
        assert key[3] in PRIMES and 0<=r<key[3]
        residues[key]=r

    with open(sys.argv[2], newline="") as stream:
        oracle={(F(row["beta"]),int(row["i"]),int(row["j"])):F(row["S"])
                for row in csv.DictReader(stream)}
    assert len(oracle)==320 and all(is_prime(p) for p in PRIMES)
    modulus=prod(PRIMES)
    failures=[]
    entries=0
    minimum_margin=None
    for beta in BETAS:
        n,d=beta.numerator,beta.denominator
        denominator=16*24**3*(4*d)**6
        bound=64*24**3*(4*(n+d))**6
        assert modulus>2*bound
        margin=modulus//(2*bound)
        minimum_margin=margin if minimum_margin is None else min(minimum_margin,margin)
        for i in range(8):
            for j in range(8):
                key=beta,i,j
                num=oracle[key]*denominator
                assert num.denominator==1 and abs(num)<=bound
                values={p:residues[(*key,p)] for p in PRIMES}
                x=reconstruct(values)
                if any(values[p]!=int(num)%p for p in PRIMES) or x!=num or abs(x)>bound:
                    failures.append([str(beta),i,j,str(num),str(x)])
                if beta==0:
                    assert F(x,denominator)==int(i==j)
                assert oracle[key]==oracle[(beta,j,i)]
                entries+=1
    print(json.dumps({"entries":entries,"residues":len(records),
                      "crt_minimum_margin":minimum_margin,
                      "failures":failures,"pass":not failures}, indent=2))
    return bool(failures)


if __name__=="__main__":
    sys.exit(main())
