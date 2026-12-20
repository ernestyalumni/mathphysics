#!/usr/bin/env python3
"""Prepare exact modular interval Gram data and recover signed CRT bounds."""
import argparse
import csv
from fractions import Fraction as F
from itertools import product
from math import isqrt,lcm
import sys

GRID=("0","3/10","1","2","11949/5000")
DEG2=tuple(a for a in product(range(3),repeat=4) if sum(a)<=2)
DEG4=tuple(a for a in product(range(5),repeat=4) if sum(a)<=4)
IDS={a:i for i,a in enumerate(DEG2)}
SCALE=2**80
PRODUCT_SCALE=SCALE**3


def features(path):
    entries={}
    with open(path,newline="") as src:
        for row in csv.DictReader(src):
            state=int(row["state"])
            exp=tuple(map(int,row["exponent"]))
            assert len(exp)==12 and state>=0 and F(row["coef_imag"])==0
            ids=tuple(IDS[exp[k:k+4]] for k in (0,4,8))
            val=F(row["coef_real"])
            assert val and (state,ids) not in entries
            entries[state,ids]=val
    states=sorted({state for state,_ in entries})
    assert states==list(range(len(states))) and states
    offsets=[0]
    terms=[]
    divisors=[]
    limits=[]
    for state in states:
        local=sorted((ids,c) for (i,ids),c in entries.items() if i==state)
        div=lcm(*(c.denominator for _,c in local))
        raw=[(*ids,int(c*div)) for ids,c in local]
        terms.extend(raw)
        offsets.append(len(terms))
        divisors.append(div)
        limits.append(sum(abs(x[-1]) for x in raw))
    return offsets,terms,divisors,limits


def read_moments(path):
    values={}
    with open(path,newline="") as src:
        for row in csv.DictReader(src):
            s=str(F(row["s"]))
            exp=tuple(map(int,row["exponent"]))
            lo,hi=int(row["lo_int"]),int(row["hi_int"])
            key=s,exp
            assert s in GRID and exp in DEG4 and key not in values and 0<=lo<=hi<=SCALE
            values[key]=lo,hi
    assert len(values)==len(GRID)*len(DEG4)
    return values


def prime(p):
    return p>2 and p%2==1 and all(p%d for d in range(3,isqrt(p)+1,2))


def prime_set(limits):
    target=2*PRODUCT_SCALE*max(limits)**2
    modulus=1
    out=[]
    for p in range(2**31-1,2**30,-2):
        if prime(p):
            out.append(p)
            modulus*=p
            if len(out)>=2 and modulus>target:
                return out
    raise RuntimeError("CRT prime budget exhausted")


def prepare(feature_path,moment_path):
    offsets,terms,divisors,limits=features(feature_path)
    table=read_moments(moment_path)
    primes=prime_set(limits)
    print("N39d",len(divisors),len(terms),len(primes))
    print(*offsets)
    for p in primes:
        print(p)
        for a,b,c,w in terms:
            print(a,b,c,abs(w)%p,1 if w>0 else -1)
        for s in GRID:
            for exp in DEG4:
                lo,hi=table[s,exp]
                print(lo%p,hi%p)


def residues(path,n,primes):
    out={}
    with open(path,newline="") as src:
        for row in csv.DictReader(src):
            s=str(F(row["s"]))
            i,j,p=int(row["i"]),int(row["j"]),int(row["prime"])
            lo,hi=int(row["lo_residue"]),int(row["hi_residue"])
            key=s,i,j,p
            assert s in GRID and 0<=i<=j<n and p in primes and key not in out
            assert 0<=lo<p and 0<=hi<p
            out[key]=lo,hi
    assert len(out)==len(GRID)*n*(n+1)//2*len(primes)
    return out


def reconstruct(values,primes):
    x,modulus=0,1
    for residue,p in zip(values,primes):
        x+=modulus*((residue-x)*pow(modulus,-1,p)%p)
        modulus*=p
    return x-modulus if 2*x>modulus else x


def read_reference(path,n):
    reference={}
    with open(path,newline="") as src:
        for row in csv.DictReader(src):
            s=str(F(row["s"]))
            i,j=int(row["i"]),int(row["j"])
            lo,hi=F(row["lo"]),F(row["hi"])
            assert s in GRID and 0<=i<=j<n and (s,i,j) not in reference and lo<=hi
            reference[s,i,j]=lo,hi
    assert len(reference)==len(GRID)*n*(n+1)//2
    return reference


def read_norms(path,n):
    data={}
    with open(path,newline="") as src:
        for row in csv.DictReader(src):
            i=int(row["state"])
            assert i not in data
            data[i]=F(row["norm2"])
    assert sorted(data)==list(range(n)) and all(x>0 for x in data.values())
    return data


def recover(feature_path,residue_path,states_path,reference_path):
    offsets,terms,divisors,limits=features(feature_path)
    n=len(divisors)
    primes=prime_set(limits)
    data=residues(residue_path,n,primes)
    norms=read_norms(states_path,n)
    reference=read_reference(reference_path,n) if reference_path else None
    output={}
    broad=0
    for s in GRID:
        for i in range(n):
            for j in range(i,n):
                pairs=[data[s,i,j,p] for p in primes]
                lo,hi=(reconstruct(values,primes) for values in zip(*pairs))
                limit=PRODUCT_SCALE*limits[i]*limits[j]
                assert -limit<=lo<=hi<=limit
                denominator=PRODUCT_SCALE*divisors[i]*divisors[j]
                interval=F(lo,denominator),F(hi,denominator)
                if s=="0":
                    expected=norms[i] if i==j else F(0)
                    assert interval[0]<=expected<=interval[1]
                if interval[1]-interval[0]>=F(1,10**12):
                    broad+=1
                output[s,i,j]=interval
    if reference is not None:
        assert output==reference,"independent exact endpoint mismatch"
    sys.stderr.write(f"{len(output)} intervals; {broad} widths >= 1e-12\n")
    writer=csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(("s","i","j","lo","hi"))
    for (s,i,j),(lo,hi) in output.items():
        writer.writerow((s,i,j,lo,hi))


def main():
    parser=argparse.ArgumentParser()
    sub=parser.add_subparsers(dest="action",required=True)
    prep=sub.add_parser("prepare")
    prep.add_argument("features")
    prep.add_argument("moments")
    rec=sub.add_parser("recover")
    rec.add_argument("features")
    rec.add_argument("residues")
    rec.add_argument("states")
    rec.add_argument("--reference")
    args=parser.parse_args()
    if args.action=="prepare":
        prepare(args.features,args.moments)
    else:
        recover(args.features,args.residues,args.states,args.reference)


if __name__=="__main__":
    main()
