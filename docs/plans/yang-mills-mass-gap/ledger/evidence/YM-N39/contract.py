#!/usr/bin/env python3
"""Prepare modular sparse feature data and reconstruct audited exact Grams."""
import argparse
import csv
from fractions import Fraction as F
from itertools import product
from math import lcm, isqrt, prod
import sys

GRID=("0","1/10","1/2")
WEIGHTS={"0":(1,0,1),"1/10":(21,1,20),"1/2":(5,1,4)}
MONOMIALS=tuple(v for v in product(range(3),repeat=4) if sum(v)<=2)
MONOMIAL_ID={v:i for i,v in enumerate(MONOMIALS)}
SCALE=192**3


def read_features(path):
    terms={}
    with open(path,newline="") as stream:
        for row in csv.DictReader(stream):
            s=int(row["state"])
            e=tuple(int(d) for d in row["exponent"])
            assert len(e)==12 and 0<=s
            ids=tuple(MONOMIAL_ID[e[k:k+4]] for k in (0,4,8))
            c=(F(row["coef_real"]),F(row["coef_imag"]))
            assert c!=(0,0) and (s,ids) not in terms
            terms[s,ids]=c
    states=sorted({s for s,_ in terms})
    assert states==list(range(len(states))) and states
    offsets=[0]
    integers=[]
    divisors=[]
    bounds=[]
    for s in states:
        local=sorted((ids,c) for (state,ids),c in terms.items() if state==s)
        div=lcm(*(x.denominator for _,c in local for x in c))
        total=0
        for ids,c in local:
            pair=tuple(int(x*div) for x in c)
            total+=sum(abs(x) for x in pair)
            integers.append((*ids,*pair))
        offsets.append(len(integers))
        divisors.append(div)
        bounds.append(total)
    return offsets,integers,divisors,bounds


def is_prime(p):
    return p>2 and p%2==1 and all(p%d for d in range(3,isqrt(p)+1,2))


def prime_set(bounds):
    limit=2*SCALE*22**6*max(bounds)**2
    chosen=[]
    modulus=1
    for p in range(2**31-7,2**30,-8):
        if is_prime(p):
            chosen.append(p)
            modulus*=p
            if len(chosen)>=2 and modulus>limit:
                return chosen
    raise ValueError("CRT modulus search exhausted")


def square_root(value,p):
    # Tonelli-Shanks for odd verified primes.
    assert value and pow(value,(p-1)//2,p)==1
    odd=p-1
    steps=0
    while odd%2==0:
        odd//=2
        steps+=1
    z=2
    while pow(z,(p-1)//2,p)!=p-1:
        z+=1
    c=pow(z,odd,p)
    x=pow(value,(odd+1)//2,p)
    t=pow(value,odd,p)
    m=steps
    while t!=1:
        i=1
        while i<m and pow(t,2**i,p)!=1:
            i+=1
        assert i<m
        b=pow(c,2**(m-i-1),p)
        x=x*b%p
        t=t*b*b%p
        c=b*b%p
        m=i
    assert x*x%p==value
    return x


def prepare(features):
    offsets,terms,divisors,bounds=read_features(features)
    primes=prime_set(bounds)
    print("N39",len(divisors),len(terms),len(primes))
    print(*offsets)
    for p in primes:
        root=square_root((p+1)//2,p)
        print(p,root)
        for a,b,c,r,i in terms:
            print(a,b,c,r%p,i%p)


def read_residues(path,m,primes):
    residues={}
    with open(path,newline="") as stream:
        for row in csv.DictReader(stream):
            b=row["beta"]
            i,j=int(row["i"]),int(row["j"])
            p=int(row["prime"])
            values=(int(row["real_residue"]),int(row["imag_residue"]))
            key=(b,i,j,p)
            assert b in GRID and 0<=i<=j<m and p in primes
            assert key not in residues and all(0<=v<p for v in values)
            residues[key]=values
    assert len(residues)==len(GRID)*m*(m+1)//2*len(primes)
    return residues


def crt(values,primes):
    x,modulus=0,1
    for residue,p in zip(values,primes):
        x+=modulus*((residue-x)*pow(modulus,-1,p)%p)
        modulus*=p
    if 2*x>modulus:
        x-=modulus
    return x


def recover(features,residue_path):
    offsets,terms,divisors,bounds=read_features(features)
    m=len(divisors)
    primes=prime_set(bounds)
    residues=read_residues(residue_path,m,primes)
    output={}
    for b in GRID:
        A,B,D=WEIGHTS[b]
        for i in range(m):
            for j in range(i,m):
                data=[residues[b,i,j,p] for p in primes]
                components=[crt(v,primes) for v in zip(*data)]
                limit=SCALE*(A+B)**6*bounds[i]*bounds[j]
                assert all(abs(x)<=limit for x in components)
                den=SCALE*D**6*divisors[i]*divisors[j]
                output[b,i,j]=tuple(F(x,den) for x in components)
    return m,output


def reference(path,m,regression):
    values={}
    with open(path,newline="") as stream:
        for row in csv.DictReader(stream):
            b=str(F(row["beta"]))
            if regression:
                if int(row["i"])!=0 or int(row["j"])!=0:
                    continue
                i,j=int(row["k"]),int(row["l"])
                val=(F(row["moment"]),F(0))
            else:
                i,j=int(row["i"]),int(row["j"])
                val=(F(row["real"]),F(row["imag"]))
            key=(b,i,j)
            assert b in GRID and 0<=i<=j<m and key not in values
            values[key]=val
    assert len(values)==len(GRID)*m*(m+1)//2
    return values


def norm_table(path,m):
    if path is None:
        return [F(1)]*m
    norms={}
    with open(path,newline="") as stream:
        for row in csv.DictReader(stream):
            i=int(row["state"])
            assert i not in norms
            norms[i]=F(row["norm2"])
    assert sorted(norms)==list(range(m)) and all(v>0 for v in norms.values())
    return [norms[i] for i in range(m)]


def integer_positive(matrix):
    n=len(matrix)
    scale=lcm(*(v.denominator for row in matrix for v in row))
    work=[[int(v*scale) for v in row] for row in matrix]
    previous=1
    for k in range(n):
        pivot=work[k][k]
        if pivot<=0:
            return False
        for i in range(k+1,n):
            for j in range(k+1,n):
                work[i][j],rem=divmod(pivot*work[i][j]-work[i][k]*work[k][j],previous)
                assert rem==0
        previous=pivot
    return True


def positive(gram,b,m):
    re=[[F(0) for j in range(m)] for i in range(m)]
    im=[[F(0) for j in range(m)] for i in range(m)]
    for i in range(m):
        for j in range(i,m):
            r,v=gram[b,i,j]
            re[i][j]=re[j][i]=r
            im[i][j]=v
            im[j][i]=-v
            if i==j:
                assert v==0
    if not any(v for row in im for v in row):
        return integer_positive(re)
    block=[r+[-v for v in s] for r,s in zip(re,im)]
    block.extend(s+r for r,s in zip(re,im))
    return integer_positive(block)


def compare(args):
    m,actual=recover(args.features,args.residues)
    expected=reference(args.oracle,m,args.regression)
    assert actual==expected,"exact cross-family Gram mismatch"
    norms=norm_table(args.states,m)
    for i in range(m):
        for j in range(i,m):
            assert actual["0",i,j]==(norms[i] if i==j else F(0),F(0))
    assert all(positive(actual,b,m) for b in GRID)
    writer=csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(("beta","i","j","real","imag"))
    for (b,i,j),value in actual.items():
        writer.writerow((b,i,j,*value))


def main():
    parser=argparse.ArgumentParser()
    sub=parser.add_subparsers(dest="action",required=True)
    prep=sub.add_parser("prepare")
    prep.add_argument("features")
    check=sub.add_parser("compare")
    check.add_argument("features")
    check.add_argument("residues")
    check.add_argument("oracle")
    check.add_argument("--states")
    check.add_argument("--regression",action="store_true")
    args=parser.parse_args()
    if args.action=="prepare":
        prepare(args.features)
    else:
        compare(args)


if __name__=="__main__":
    main()
