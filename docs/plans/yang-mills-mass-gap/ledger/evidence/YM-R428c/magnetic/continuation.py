"""Uniform continuation of the magnetic trace using the C1 closed supports."""
from functools import lru_cache
from itertools import product
from math import factorial
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from response import (F,TUPLES,DOUBLE,pin,add,down,up,directed,match,reject,
                      divpair,load_report,analyze)

GRID=(0,1,3,10,30,100,200,300,500,750,1000,1250,1500,2000,2500,3000,4000)
C1="5b4434b06ff322188710bcc685bd158216ed07e6b151272db6180b59160373e2"
SCALE=10**65


def supports(dst):
    rows=pin(dst.parent/"su2"/"desktop"/"faces.txt",C1)
    assert rows==pin(dst.parent/"su2"/"laptop"/"faces.txt",C1)
    mask,*h=map(int,rows[0].split())
    assert mask==0 and len(rows)==2**14 and len(h)==25
    assert h[0]==h[24]==1 and sum(h)==1024 and h[4]==6 and h[2]==0
    assert not any(h[1::2])
    return tuple(h)


@lru_cache(None)
def hyper(x,odd):
    a=123 if odd else 122
    assert x>=0 and x*x<(a+1)*(a+2)
    y=sum(x**j/factorial(j) for j in range(int(odd),a,2))
    y+=x**a/factorial(a)/(1-x*x/((a+1)*(a+2)))
    return F(-(-y.numerator*SCALE//y.denominator),SCALE)


@lru_cache(None)
def tails(h,x):
    if x==0:
        return F(0),F(0)
    c=hyper(x,False)
    s=hyper(x,True)
    v=sum(z*c**(24-j)*s**j for j,z in enumerate(h) if z)
    first=v-1-12*x*x
    old=hyper(24*x,False)-1-288*x*x
    assert 0<=first<=old
    return first,old


def bounds(z,c,y,err,full):
    return (max(F(0),z[0]+y*c[0]-(0 if full else err*z[1])),
            z[1]+y*c[1]+err*z[1])


def decide(l,u):
    assert 0<=l<=u<=1
    def one(d):
        x=F(-1,d)
        low=sum(x**j/factorial(j) for j in range(10))
        high=low+x**10/factorial(10)
        return 1 if l>high else -1 if u<low else 0
    return (down(l),up(u),one(45),one(80))


def pure(short,long):
    return long[0]/short[1]**2,min(F(1),long[1]/short[0]**2)


def point(z,z2,c,c2,y,r,t):
    l,u=pure(bounds(z,c,y,r,True),bounds(z2,c2,y,t,True))
    j,k=divpair(c,z)
    m,n=divpair(c2,z2)
    delta=1 if (1+y*j)**2>1+y*n+t else -1 if (1+y*k+r)**2<1+y*m else 0
    return (*decide(l,u),delta)


def uniform(z,z2,c,c2,y,r,t):
    if not y:
        return decide(*pure(z,z2))
    a,b=divpair(c,z)
    j,k=divpair(c2,z2)
    lo=z2[0]/z[1]**2
    hi=z2[1]/z[0]**2
    low=min(lo,lo*(1+y*j)/(1+y*b+r)**2)
    high=max(hi,hi*(1+y*k+t)/(1+y*a)**2)
    num=k+t/y
    # If the derivative changes sign, the peak has value
    # num²/(4*a*(num-a)) before the initial purity factor.
    if num>2*a and num-2*a<num*a*y:
        high=max(high,hi*num*num/(4*a*(num-a)))
    return decide(low,min(F(1),high))


def calculate(dst,inputs):
    h=supports(dst)
    data={("faces",):h}
    base={}
    for n,q in TUPLES:
        for f in range(9):
            row=inputs["basis",n,q,f]
            base[n,q,f]=(row[:2],row[2:])
        for i in GRID:
            s=F(i,100000)
            r,o=tails(h,q*s)
            add(data,("tail",n,q,i),(up(r),up(o)))
            for f in range(9):
                z,c=base[n,q,f]
                pair=bounds(z,c,s*s,r,f==8)
                if i==0:
                    assert pair==z
                add(data,("trace",n,q,i,f),directed(pair))
    for n,q in DOUBLE:
        z,c=base[n,q,8]
        w,d=base[n,2*q,8]
        assert z[0]>0 and w[0]>0
        for i in GRID:
            s=F(i,100000)
            r,o=tails(h,q*s)
            t,v=tails(h,2*q*s)
            args=(z,w,c,d,s*s)
            add(data,("point",n,q,i),point(*args,r,t))
            add(data,("bound",n,q,i),uniform(*args,r,t))
            add(data,("old",n,q,i),uniform(*args,o,v))
    return data


def read(path):
    out={}
    for line in path.read_text().splitlines():
        tag,*values=line.split()
        a=tuple(map(int,values))
        size={"faces":0,"tail":3,"trace":4,"point":3,"bound":3,"old":3}[tag]
        add(out,(tag,*a[:size]),a[size:])
    return out


def verify(dst):
    a=read(dst/"continuation.txt")
    b=read(dst/"other-continuation.txt")
    match(a,b)
    inputs=load_report(dst/"basis.txt")
    match(inputs,load_report(dst/"other-basis.txt"))
    physical=analyze(dst)[0]
    match(inputs,{k:v for k,v in physical.items() if k[0]=="basis"})
    match(calculate(dst,inputs),a)
    print("matched",len(a),"records including all sector baselines")
    h=a["faces",]
    bad=h[:4]+(h[4]-1,)+h[5:]
    k=("tail",23898,6,1000)
    x=F(6,100)
    reject("size-four support",match,{**a,k:tuple(map(up,tails(bad,x)))},b)
    z0=inputs["basis",23898,6,8]
    z2=inputs["basis",23898,12,8]
    k=("point",23898,6,1000)
    t=point(z0[:2],z2[:2],z0[2:],z2[2:],F(1,10000),tails(h,x)[0],F(0))
    reject("missing long-box error",match,{**a,k:t},b)
    k=("trace",23898,6,1000,1)
    reject("sector",match,{**a,k:a["trace",23898,6,1000,3]},b)
    k=("tail",23898,6,1000)
    reject("missing q",match,{**a,k:tuple(map(up,tails(h,F(1,100))))},b)
    def last(kind,n,q,index):
        original=a[kind,n,q,0][index]
        if original==0:
            return -1
        keep=0
        for i in GRID:
            if a[kind,n,q,i][index]!=original:
                break
            keep=i
        return keep
    for n,q in DOUBLE:
        print("range",n,q,"initial",*a["bound",n,q,0][2:],
              "new",*(last("bound",n,q,j) for j in (2,3)),
              "old",*(last("old",n,q,j) for j in (2,3)))
        print("sign",n,q,*(a["point",n,q,i][-1] for i in GRID))
        for i in (0,10,300,1000):
            print("point",n,q,i,*a["point",n,q,i])
    print("C3R-1",a["bound",23898,6,300][2:]==(1,1))
    print("C3R-2",all(z!=1 for z in a["bound",23898,6,4000][2:]))
    print("C3R-3",a["bound",23898,4,300][2:]==(-1,-1))
    print("C3R-4",a["bound",40000,8,200][3]==-1)
    print("C3R-5",last("bound",23898,6,3)>=2*last("old",23898,6,3)>0)
    print("C3R-6",a["point",23898,6,10][-1]!=0)


if __name__=="__main__":
    assert __debug__
    dst=Path(sys.argv[2])
    if sys.argv[1]=="reduce":
        for key,row in calculate(dst,load_report(dst/"basis.txt")).items():
            print(*key,*row)
    elif sys.argv[1]=="verify":
        verify(dst)
    else:
        raise ValueError("reduce or verify")
