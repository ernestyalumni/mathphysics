"""Uniform band majorant and vacuum-subtracted matrix in the physical norm."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"magnetic"))
from response import add,match,reject,up,down,pin
from math import ceil

K1="f704b54f111ba21f81d5efd265855d6370ff8b88afb696710a143f2ded765e15"
MS=(0,9,12,13,16)
NORM={9:F(2),12:F(8),13:F(6),16:F(9,2)}
DIM={9:2**6,12:2**8,13:3*2**6,16:3**4}
GRID=tuple(sorted({F(k,1000) for k in range(1,201)}|
                  {F(1,d) for d in (256,128,64,32,16,8,10000,100000)}))
Q=F(71,840)
SCALE=10**70
OUT=10**16
D1=F(4,3)
D2=F(3,4)


def rational(r):
    return r.numerator,r.denominator


def links():
    back=max(F(4*(1 if m==16 else 2),6*DIM[m])*NORM[m] for m in NORM)
    forth=sum(F((1 if m==16 else 12)*abs(12-m),4*36)*NORM[m] for m in NORM)
    assert (back,forth)==(F(1,24),F(9,8))
    return back,forth


def channel(n,h,number=12):
    # Identity, adjacent relation, and all-ones matrix on plaquette indices.
    Id=int(h==0)
    Adj=int(h==1)
    return {0:F(1,4),9:F(number*Id+Adj,16),13:F(3*(number*Id+Adj),16),
            12:F((n-14)*Id+1-Adj,4),16:F(Id,4)}


def matrix(n,h,number=12,vacuum=True,omit=None):
    w=channel(n,h,number)
    if not vacuum:
        w[0]=F(0)
    diagonal=F(n*int(h==0),24)
    first=diagonal+sum(F(6-m,36)*w[m] for m in MS)
    returns=sum(F(m*(12-m),36*(m-6))*w[m] for m in MS if m and m!=omit)
    return first-returns


def slope(e):
    # Full column sums of the short-range part only.
    norm={m:channel(0,0)[m]+12*channel(0,1)[m] for m in (9,13,16)}
    return sum(F(abs(m*(12-m)),36*(m-6)*(m-6-e))*norm[m] for m in norm)


def constants(i,e):
    a,b=links() if i else (D1,D1)
    c=F(3-e,9)
    return D1-a,D1-b,c,6*(D2+a*b/c)


@lru_cache(None)
def formal(i,e):
    A,B,c,second=constants(i,e)
    # (c-D) F = 6(c D - (A+B) w D + A B w^2).
    d=[F(0),D1,D2]
    for k in range(3,65):
        d.append(sum(d[j]*d[k-j] for j in range(1,k))/2)
    v=[F(0)]
    for k in range(1,65):
        rhs=6*(c*d[k]-(A+B)*d[k-1]+A*B*int(k==2))
        v.append((rhs+sum(v[j]*d[k-j] for j in range(1,k)))/c)
    assert v[2]==second and all(x>0 for x in v[1:])
    return tuple(v)


def delta(t):
    r=1-F(8,3)*t+F(5,18)*t*t
    h=isqrt(r.numerator*SCALE**2//r.denominator)
    assert h*h<=r*SCALE**2<(h+1)**2
    return 1-F(h,SCALE)


def decision(i,e,t,miss=False):
    A,B,c,second=constants(i,e)
    H=slope(e)
    if delta(t)>=c or H*t*t>=1:
        return None

    def J(x):
        d=delta(x)
        assert d<c and c>A*x and c>B*x
        return 6*((c-(A+B)*x)*d+A*B*x*x)/(c-d)

    g=((J(t)+J(-t))/2-second*t*t)/t**4
    if miss:
        g-=formal(i,e)[4]
    else:
        assert formal(i,e)[4]<=g
    c4=(g+Q*H)/(1-H*t*t)
    w=Q*t*t
    radius=c4*t**4
    ok=(radius<w if e==0 else w+radius<1)
    return g,c4,6-w-radius,6-w+radius,int(ok)


def display(row):
    if row is None:
        return ()
    g,c,l,h,ok=row
    return (ceil(g*OUT),ceil(c*OUT),down(l),up(h),ok)


def compute(dst):
    # The K1 digest is a dependency check, not a replacement for the norm proof.
    pin(dst.parent/"ground"/"verify.log",K1)
    ans={("links",):(*rational(links()[0]),*rational(links()[1]))}
    for l in (0,6,8,12,16):
        n=3*l**3
        for h in range(3):
            for m,v in channel(n,h).items():
                add(ans,("weight",l,h,m),rational(v))
            u=matrix(n,h)
            assert u==(F(-11,840),F(-1,168),0)[h]
            add(ans,("effective",l,h),rational(u))
        for d in (12,0):
            v=matrix(n,0)+d*matrix(n,1)
            assert v==(-Q if d else F(-11,840))
            add(ans,("branch",l,d),rational(v))
    for e in (0,1):
        add(ans,("slope",e),rational(slope(e)))
        for i in (0,1):
            for k,v in enumerate(formal(i,e)):
                if k:
                    add(ans,("series",i,e,k),rational(v))
            for t in GRID:
                v=decision(i,e,t)
                key=("unsafe" if v is None else "test",i,e,*rational(t))
                add(ans,key,display(v))
    return ans


def read(path):
    ans={}
    for line in path.read_text().splitlines():
        tag,*v=line.split()
        k={"links":0,"slope":1,"branch":2,"effective":2,"weight":3,
           "series":3,"test":4,"unsafe":4}[tag]
        w=tuple(map(int,v))
        add(ans,(tag,*w[:k]),w[k:])
    return ans


def verify(dst):
    a=read(dst/"producer.txt")
    b=read(dst/"independent.txt")
    match(a,b)
    match(a,compute(dst))
    print("matched",len(a),"rows")
    assert all(matrix(1,h)-matrix(0,h)==0 for h in range(3))
    print("links",links(),"H",slope(0),slope(1))
    def fault(msg,key,bad):
        reject(msg,match,{key:bad},{key:b[key]})
    fault("vacuum",("effective",6,2),rational(matrix(648,2,vacuum=False)))
    fault("neighbors",("effective",6,0),rational(matrix(648,0,number=11)))
    fault("missing adjoint",("effective",6,0),rational(matrix(648,0,omit=13)))
    key=("test",1,0,1,50)
    fault("fourth term",key,display(decision(1,0,F(1,50),True)))
    fault("formal only",key,(0,0,down(6-Q/2500),up(6-Q/2500),1))
    unsafe=next(k for k in a if k[0]=="unsafe")
    fault("past resolvent",unsafe,(1,))
    ends={}
    for i in (0,1):
        for e in (0,1):
            print("series",i,e,*formal(i,e)[1:5])
            last=F(0)
            finished=False
            for t in GRID:
                v=decision(i,e,t)
                if v is None or v[-1]==0:
                    finished=True
                else:
                    assert not finished
                    last=t
            ends[i,e]=last
            print("last",i,e,last,*display(decision(i,e,last)))
            if i:
                for t in (F(1,256),F(1,100),F(1,50),F(1,40),F(1,32),F(1,10),F(1,8)):
                    print("at",i,e,t,*display(decision(i,e,t)))
    print("K2-1",matrix(0,2)==0 and matrix(0,2,vacuum=False)!=0)
    print("K2-2",F(1,50)<=ends[1,0]<F(1,32),decision(1,0,F(1,50))[1]<160)
    t=F(1,256)
    g,c,l,u,ok=decision(1,0,t)
    print("K2-3",u-l<F(1,10**7),ok and l*l>36*(1-F(8,3)*t+F(5,18)*t*t))
    print("K2-4",ends[1,0]>=2*ends[0,0])
    print("K2-5",ends[1,1]>=F(1,8))
    print("K2-6",max(ends.values())<F(1,5))


if __name__=="__main__":
    assert __debug__
    dst=Path(sys.argv[2])
    if sys.argv[1]=="create":
        for key,value in compute(dst).items():
            print(*key,*value)
    elif sys.argv[1]=="verify":
        verify(dst)
    else:
        raise ValueError("create or verify")
