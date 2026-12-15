"""All-spin first gap from parity, electric channels and directed arithmetic."""
from collections import Counter
from functools import lru_cache
from math import isqrt,lcm
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"magnetic"))
from response import F,Q,add,match,pin,series,up,down,reject
from continuation import hyper

NS=(3520,5450,6000,10000,20400,22700,23700,23898,24734,26000,30000,
    40000,60000,80000)
GRID=(0,1,10,100,300,500,750,1000,1250,1500,1750,2000,2250,2500,2750,
      3000,3250,3500,3750,4000,4250,4500,4750,5000,5250,5500,5750,
      6000,7000,8000,9000,10000,12500,15000,17500,20000)
MODES=(4,2,0,-2)
HAAR="f4c5dc7567b54c184e253b2fb9e4dc0f1cb0b27361dabd721d39a8907e114a4b"
DEN=10**40
ROOT=10**55
ARG=10**36
ODDS=lcm(*range(1,72,2))


def floor(x,s):
    return x.numerator*s//x.denominator


def ceil(x,s):
    return -floor(-x,s)


@lru_cache(None)
def root(x):
    r=isqrt(floor(x,ROOT**2))
    if r*r*x.denominator<ROOT*ROOT*x.numerator:
        r+=1
    assert (r-1)**2<x*ROOT**2<=r**2
    return F(r,ROOT)


@lru_cache(None)
def log_series(integer,high):
    # 2*atanh(t) to degree 71 in one integer sum, t=integer/ARG.
    assert 0<=integer<ARG
    p=sum(integer**i*ARG**(71-i)*(ODDS//i) for i in range(1,72,2))
    out=F(2*p,ODDS*ARG**71)
    if high:
        out+=F(2*integer**73,73*ARG**71*(ARG**2-integer**2))
    return out


def neglog(t,high):
    assert 0<t<=1
    power=0
    while 2*t<1:
        t*=2
        power+=1
    rd=ceil if high else floor
    return (log_series(rd((1-t)/(1+t),ARG),high)
            +power*log_series(rd(F(1,3),ARG),high))


def sources(dst):
    data=series(dst.parent/"all-spin"/"producer.txt")
    assert data==series(dst.parent/"all-spin"/"independent.txt")
    assert tuple(sorted(n for n,j in data if j==1 and n))==NS
    moments={}
    for row in pin(dst.parent/"haar"/"verify.log",HAAR):
        v=row.split()
        if v[0]=="mode":
            add(moments,(int(v[1]),int(v[2])),F(v[3]))
        elif v[0]=="entry" and v[2]=="-1":
            add(moments,(int(v[1]),4),F(v[4]))
    assert len(moments)==8
    raw={n:(data[n,1][0],data[n,2][0]) for n in NS}
    return moments,raw


def contract(dst):
    data=sources(dst)[1]
    return " ".join(map(str,GRID))+"\n"+"".join(
        f"{n} {v} {w}\n" for n,(v,w) in data.items())


def interval(h):
    r,c=h
    assert 0<c<r<Q
    return (F(r,Q)**2,F(c,Q)),(F(r+1,Q)**2,F(c+1,Q))


@lru_cache(None)
def eval_at(x,c,d,wrong=False):
    if d==4:
        pairs=((x*x,F(6)),)
        rho=x*x
    else:
        pairs=((x*x,F(4)),(x,F(2+d,4)),(x*c,F(3,2)))
        if wrong:
            pairs=((x*x,F(4)),(x,F(1,2)),(x*c,F(3,2)))
        rho=x
    H=sum(w*p/(1-p) for p,w in pairs)
    G=sum(w*p/(1-p)**2 for p,w in pairs)
    return rho/(1-rho),H,G


def curvature(x,c):
    # Independently derive the coefficient by subtracting the two
    # eigenvalue corrections and check the simplified identity.
    v=F(1,4)+eval_at(x,c,2)[1]-eval_at(x,c,4)[1]
    assert v==F(1,4)+x/(1+x)+3*c*x/(2*(1-c*x))
    return v


@lru_cache(None)
def arguments(i):
    t=F(i,100000)
    z=24*t
    return t*t,z,hyper(z,False),hyper(z,True)


def bounds(mom,pair,d,i,fault=None):
    m2,m4=mom[2,d],mom[4,d]
    if fault=="moment" and d!=4:
        m4-=F(3,16)
    y,z,C,S=arguments(i)
    h=eval_at(*pair[0],d,fault=="channel")[1]
    f,u,g=eval_at(*pair[1],d,fault=="channel")
    e=f*(C-1)
    o=f*S if fault!="offdiag" else F(0)
    assert e+o<1
    k=root(u)
    if i:
        factor=root(f*m4)/(24*z)
        j=factor*(S-z)
        b=factor*(C-1)
        p=m4*(C-1-z*z/2)/(576*z*z)
    else:
        j=b=p=F(0)
    a=k+j
    # Diagonalize the parity majorant along its two eigenvectors.
    upper=m2/2+p+((a+b)**2/(1-e-o)+(a-b)**2/(1-e+o))/2
    lower=max(m2/2,(m2/2+h-2*k*j)/(1+y*g))
    assert 0<lower<=m2/2+h<=m2/2+u<=upper
    return floor(lower,DEN),ceil(upper,DEN)


def gap(pair,mode,i):
    y,z,C,S=arguments(i)
    vl,vu=mode[4]
    f=max(mode[d][0] for d in MODES[1:])
    g=max(mode[d][1] for d in MODES[1:])
    l=pair[0][0]*(DEN+y*f)/(DEN+y*vu)
    r=min(pair[1][0]*(C+S),pair[1][0]*(DEN+y*g)/(DEN+y*vl))
    lo=F(floor(l,10**30),10**30)
    hi=F(ceil(r,10**30),10**30)
    assert 0<lo<=l<=r<=hi<=1
    gl=neglog(hi,False)
    gu=neglog(lo,True)
    assert 0<=gl<=gu
    d=bool(i) and f>vu
    u=bool(i) and mode[2][0]>max(mode[0][1],mode[-2][1])
    t=u and mode[0][0]>mode[-2][1]
    return down(lo),up(hi),down(gl),up(gu),int(d),int(u),int(t)


def calculate(dst):
    mom,src=sources(dst)
    out={}
    for n in NS:
        pair=interval(src[n])
        add(out,("curve",n),(down(curvature(*pair[0])),up(curvature(*pair[1]))))
        prev=None
        for i in GRID:
            y,z,C,S=arguments(i)
            if pair[1][0]*(C+S)>=1:
                add(out,("skip",n,i),())
                continue
            modes={}
            for d in MODES:
                modes[d]=bounds(mom,pair,d,i)
                add(out,("mode",n,i,d),modes[d])
                l,u=modes[d]
                if prev:
                    assert l<=prev[d][0]<=prev[d][1]<=u
            add(out,("gap",n,i),gap(pair,modes,i))
            prev=modes
    return out


def read(path):
    out={}
    for row in path.read_text().splitlines():
        tag,*v=row.split()
        n={"curve":1,"mode":3,"gap":2,"skip":2}[tag]
        w=tuple(map(int,v))
        add(out,(tag,*w[:n]),w[n:])
    return out


def verify(dst):
    assert contract(dst)==(dst/"input.txt").read_text()
    a=read(dst/"producer.txt")
    b=read(dst/"independent.txt")
    match(a,b)
    match(a,calculate(dst))
    print("matched",len(a),"records",Counter(k[0] for k in a))
    mom,src=sources(dst)
    key=("mode",23898,1000,2)
    for flag in ("channel","moment","offdiag"):
        wrong=bounds(mom,interval(src[23898]),2,1000,flag)
        reject(flag,match,{**a,key:wrong},b)
    bad=next(k for k in a if k[0]=="skip" and
             interval(src[k[1]])[1][0]*arguments(k[2])[2]<1)
    print("guard fault at",*bad[1:])
    reject("unsafe guard",match,{k:v for k,v in a.items() if k!=bad},b)

    def passed(n,i,idx=0):
        item=a.get(("gap",n,i))
        return item is not None and (idx==0 or bool(item[idx]))
    def reach(n,idx):
        r=0
        for i in GRID[1:]:
            if not passed(n,i,idx):
                break
            r=i
        assert not any(passed(n,i,idx) for i in GRID if i>r)
        return r
    def width(n,i):
        v=a.get(("gap",n,i))
        return v[3]-v[2] if v else 10**22
    for n in NS:
        print("range",n,*(reach(n,j) for j in (0,4,5,6)),"curve",*a["curve",n])
        for i in (0,100,500,1000,2000,3000,4000,5000):
            if passed(n,i):
                print("point",n,i,*a["gap",n,i])
    print("C5b-1",passed(23898,5000),not passed(23898,6000),passed(23898,1000,6))
    print("C5b-2",passed(23898,2000,4),width(23898,1000)<2*10**15)
    print("C5b-3",passed(40000,3000),passed(40000,500,4),passed(40000,500,5))
    print("C5b-4",passed(80000,1500),width(80000,100)<2*10**14)
    print("C5b-5",passed(5450,15000),passed(5450,2000,4))
    print("C5b-6",all(passed(n,100,j) for n in NS for j in (4,5,6)),
          all(a["curve",n][0]>0 for n in NS))


if __name__=="__main__":
    assert __debug__
    dst=Path(sys.argv[2])
    if sys.argv[1]=="create":
        (dst/"input.txt").write_text(contract(dst))
        for key,v in calculate(dst).items():
            print(*key,*v)
    elif sys.argv[1]=="verify":
        verify(dst)
    else:
        raise ValueError("create or verify")
