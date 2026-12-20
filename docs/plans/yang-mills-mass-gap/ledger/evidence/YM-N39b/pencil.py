#!/usr/bin/env python3
"""Directed constant-ratio enclosure for the complete N38e prediction pencil."""
import argparse
import csv
from fractions import Fraction as F
from itertools import product
from math import lcm, gcd, prod
import sys

GRID=("0","1/10","1/2")
N=47
LENGTHS=(1,1,1,2,2,2)
SCALE=2**80


def read_features(path,states_path):
    features=[{} for _ in range(N)]
    with open(path,newline="") as stream:
        for row in csv.DictReader(stream):
            i=int(row["state"])
            e=tuple(int(x) for x in row["exponent"])
            c=F(row["coef_real"])
            assert 0<=i<N and len(e)==12 and all(sum(e[k:k+4])<=2 for k in (0,4,8))
            assert F(row["coef_imag"])==0 and c and e not in features[i]
            features[i][e]=c
    assert all(features) and features[0]=={(0,)*12:F(1)}
    states={}
    with open(states_path,newline="") as stream:
        for row in csv.DictReader(stream):
            i=int(row["state"])
            assert i not in states
            labels=tuple(int(x) for x in row["labels"])
            norm=F(row["norm2"])
            assert len(labels)==6 and all(0<=x<=2 for x in labels) and norm>0
            states[i]=(labels,norm)
    assert sorted(states)==list(range(N)) and states[0]==((0,)*6,F(1))
    return features,[states[i] for i in range(N)]


def read_grams(path):
    out={}
    for b in GRID:
        out[b]=[[None]*N for _ in range(N)]
    with open(path,newline="") as stream:
        for row in csv.DictReader(stream):
            b=str(F(row["beta"]))
            i,j=int(row["i"]),int(row["j"])
            r=F(row["real"])
            assert 0<=i<=j<N and out[b][i][j] is None and F(row["imag"])==0
            out[b][i][j]=out[b][j][i]=r
    assert all(x is not None for a in out.values() for row in a for x in row)
    return out


def integerize(v):
    d=lcm(*(x.denominator for x in v))
    return [int(x*d) for x in v],d


def matrix(a):
    entries,d=integerize([x for row in a for x in row])
    return [entries[i*N:(i+1)*N] for i in range(N)],d


def simplify(a,d):
    common=d
    for row in a:
        for x in row:
            common=gcd(common,x)
            if common==1:
                return a,d
    return [[x//common for x in row] for row in a],d//common


def mm(M,Q):
    a,d=M
    b,e=Q
    cols=list(zip(*b))
    out=[[sum(x*y for x,y in zip(row,col)) for col in cols] for row in a]
    return simplify(out,d*e)


def mv(M,v):
    a,d=M
    vi,e=integerize(v)
    return [F(sum(x*y for x,y in zip(row,vi)),d*e) for row in a]


def powers(S,beta,states):
    z=1+beta+5*beta*beta/8
    rates=(F(1),(beta+beta*beta)/(4*z),beta*beta/(24*z))
    c=[prod(rates[k]**l for k,l in zip(labels,LENGTHS))/norm for labels,norm in states]
    C=matrix([[c[i] if i==j else F(0) for j in range(N)] for i in range(N)])
    # Common-denominator integer matrix multiplication avoids millions of
    # rational gcd reductions for high powers of the small transfer.
    sc=mm(S,C)
    A=[None,C]
    for _ in range(2,19):
        A.append(mm(A[-1],sc))
    return A


def points():
    for signs in product((1,-1),repeat=3):
        name="".join("+" if x==1 else "-" for x in signs)
        yield name,tuple((F(x),F(0),F(0),F(0)) for x in signs)
    yield "generic",((F(1,2),)*4,(F(3,5),F(4,5),F(0),F(0)),(F(0),F(1,3),F(2,3),F(2,3)))


def feature_values(features,b):
    coordinates=[x for q in b for x in q]
    return [sum(c*prod(x**n for x,n in zip(coordinates,e) if n)
                for e,c in f.items()) for f in features]


def ratio(c,eps,m,n):
    if c[m][0]<=0 or c[n][0]<=0 or eps[m]>=1 or eps[n]>=1:
        return None,None
    r=c[m][0]/c[n][0]
    delta=(eps[m]+eps[n])/(1-eps[m])
    return (r,delta) if delta<1 else (None,None)


def positive(a):
    previous=1
    for k in range(N):
        pivot=a[k][k]
        if pivot<=0:
            return False
        for i in range(k+1,N):
            for j in range(i,N):
                a[i][j],rem=divmod(pivot*a[i][j]-a[i][k]*a[k][j],previous)
                assert rem==0
                a[j][i]=a[i][j]
        previous=pivot
    return True


def certificate(S,SA2S,SA4S,r,delta,q0):
    rg,r1,r2=r
    dg,d1,d2=delta
    eta=F(1,50)
    factors=((q0+eta)*(1-dg),-rg*(1+q0)*r1/(1-d1),rg*r2/(1+d2))
    sources=(S,SA2S,SA4S)
    coeff=[f/d for f,(_,d) in zip(factors,sources)]
    numer,den=integerize(coeff)
    work=[[sum(n*a[i][j] for n,(a,_) in zip(numer,sources))*SCALE//den
            - (N if i==j else 0) for j in range(N)] for i in range(N)]
    assert all(work[i][j]==work[j][i] for i in range(N) for j in range(N))
    return positive(work)


def hellinger(beta,P):
    x=24*beta*P
    p2=1+2*beta+2*beta*beta
    target=F(21,20)**2*(p2**9*(1+beta)**6)**P
    term=lower=F(1)
    for m in range(1,1001):
        term*=x/m
        lower+=term
        if lower>target:
            return "FAIL"
        if x<m+2:
            upper=lower+term*x/(m+1)/(1-x/(m+2))
            if upper<=target:
                return "PASS"
    return "UNRESOLVED"


def ceil12(x):
    k=-(-(x*10**12).numerator//(x*10**12).denominator)
    return f"{k//10**12}.{k%10**12:012d}"


def reduce(features,states,grams,writer):
    bounds=[sum(abs(v) for v in f.values()) for f in features]
    for label in GRID:
        beta=F(label)
        if beta==0:
            assert all(grams[label][i][j]==(states[i][1] if i==j else F(0)) for i in range(N) for j in range(N))
        S=matrix(grams[label])
        A=powers(S,beta,states)
        SA2S=mm(mm(S,A[2]),S)
        SA4S=mm(mm(S,A[4]),S)
        pin_values=list(points())
        for P in (9,18):
            t=P//3
            hstatus=hellinger(beta,P)
            for name,b in pin_values:
                assert all(sum(x*x for x in q)==1 for q in b)
                f=feature_values(features,b)
                h=prod(1+beta/2*(1+q[0]) for q in b)
                c=[None]+[[h*x for x in mv(A[l],f)] for l in range(1,P+1)]
                Z=h*sum(x*y for x,y in zip(f,c[P]))
                assert Z>0
                m=[x/Z for x in mv(S,c[P-t])]
                assert sum(x*y for x,y in zip(m,c[t]))==1
                for j in (1,2):
                    assert mv(A[j],m)==[x/Z for x in c[P-t+j]]
                    assert mv(A[j],mv(S,c[t-j]))==c[t]
                eps=[None]+[sum(abs(x)*L for x,L in zip(v[1:],bounds[1:]))/v[0]
                            if v[0]>0 else F(1) for v in c[1:]]
                rG,dG=ratio(c,eps,P-t,t)
                r1,d1=ratio(c,eps,t-1,P-t+1)
                r2,d2=ratio(c,eps,t-2,P-t+2)
                if beta==0:
                    assert dG==d1==d2==0
                for q0 in (F(1,2),F(1,15)):
                    if None in (rG,r1,r2):
                        writer.writerow((label,P,name,q0,"","","","PASS","UNRESOLVED",hstatus))
                    else:
                        passed=certificate(S,SA2S,SA4S,(rG,r1,r2),(dG,d1,d2),q0)
                        writer.writerow((label,P,name,q0,ceil12(dG),ceil12(d1),ceil12(d2),"PASS",
                                         "PASS" if passed else "UNRESOLVED",hstatus))
                    sys.stdout.flush()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("features")
    parser.add_argument("states")
    parser.add_argument("gram")
    args=parser.parse_args()
    features,states=read_features(args.features,args.states)
    grams=read_grams(args.gram)
    writer=csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(("beta","P","pin","q0","deltaG_upper","delta1_upper","delta2_upper","constant","pencil","H_budget"))
    reduce(features,states,grams,writer)


if __name__=="__main__":
    main()
