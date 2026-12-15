"""Directed finite-time logarithm radius and physical Wilson gap checks."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"radial"))
from radial import A,B,NS,ceil,floor,match,add,reject
from response import pin

RADIAL="f49c94ac68df461617c356affe5c0b76752c4ce104c7332a905817ac50f3baad"
H=10**18
N=10000


def cases(dst):
    root=dst.parent/"radial"
    lines=pin(root/"producer.txt",RADIAL)
    assert lines==pin(root/"independent.txt",RADIAL)
    terms={}
    moments={}
    for line in lines:
        tag,*v=line.split()
        if tag=="h" and v[1]=="1":
            add(terms,int(v[0]),tuple(map(int,v[2:])))
        elif tag=="t":
            add(moments,int(v[0]),tuple(map(int,v[1:])))
    assert tuple(sorted(terms))==tuple(sorted(moments))==NS
    return [(0,0,0,0,0)]+[(n,*terms[n],*moments[n]) for n in NS]


@lru_cache(None)
def grid(n):
    u={F(j,1000) for j in range(451)}
    u.update(F(1,2**j) for j in range(3,9))
    if n:
        t=F(n,10000)
        w=[F(1,j) for j in [10000,1000,200,100,50,40,32,25,20]]
        w.extend([F(9,200),t,F(1,64*ceil(6*(1+t),1)),1/(4*(t+6))])
        u.update(x*t for x in w)
    assert all(isinstance(x,F) for x in u)
    return sorted(u)


def limits(item,a):
    n,r,h,lo,hi=item
    D=F(n,10000)*(1-F(r+1,A)**4) if n else F(6)
    k=F(h,A) if n else F(3,2)
    v=hi if a else 2*B
    z=isqrt(2*v*B)
    z+=z*z<2*v*B
    assert z*z>=2*v*B and (z==0 or (z-1)**2<2*v*B)
    p=F(10*B+15*lo,128*B) if a==2 else F(0)
    assert 0<=p<F(1,2) and 0<=v<=2*B and 0<D<=6
    return D,k,v,z,p


@lru_cache(None)
def high_tail(j):
    # Exact upper for exp(x) minus terms through degree three.
    x=F(2*j,N)
    r=1/(1-x/30)
    for d in range(29,4,-1):
        r=1+x*r/d
    return x**4*r/24


@lru_cache(340000)
def slope(j,v,z):
    # R=j/N. Simultaneous fixed denominator inside both upper ceilings.
    a,b=high_tail(j).as_integer_ratio()
    f=8*j*j*(3*B*N+z*j)*b+3*v*N**3*a
    d=24*j*B*N*N*b+12*z*j*j*N*b+v*(3*N**3*a+4*j**3*b)
    return -(-f*H//(48*B*N**3*b)),-(-d*H//(24*B*N**3*b))


def second(e,wrong=False):
    # Ratio L_2/k, log's g1 coefficient on an unscaled square = 1/16.
    ratio=(8-F(e,B))/3
    repeated=(8 if wrong else 9)*(4*ratio-8)/512
    different=F(6*4*4,256)*(3*ratio/4-1)
    return repeated+different


def search(item,a):
    n=item[0]
    D,k,v,z,p=limits(item,a)
    j=0
    # For w<=1 both w and w-p*w^2 increase. A failed earlier
    # grid point cannot become feasible for a larger w.
    for u in grid(n):
        w=8*u/D
        j=max(j,ceil(w,N))
        left=ceil(w-p*w*w,H)
        out=(-1,0)
        while j<N:
            f,d=slope(j,v,z)
            if d>=H:
                j=N
                break
            if left+f<=j*(H//N):
                out=(j,floor(4*k*(1-F(d,H)),B))
                break
            j+=1
        yield ("q",n,a,u.numerator,u.denominator),out


def rows(items):
    for j,w,guard in [(5500,F(1,3),93),(4000,F(4,15),59)]:
        f,d=slope(j,2*B,2*B)
        assert w+F(f,H)<=F(j,N) and 100*d<=guard*H
        yield ("b",j),(f,d)
    for item in items:
        n,_,_,lo,hi=item
        for e in sorted({lo,hi,0,2*B}):
            yield ("c",n,e),second(e).as_integer_ratio()
        for a in range(3):
            yield from search(item,a)


def create(dst):
    items=cases(dst)
    (dst/"contract.txt").write_text("".join(
        " ".join(map(str,x))+"\n" for x in items))
    for key,value in rows(items):
        print(*key,*value)


def read(path):
    data={}
    for line in path.read_text().splitlines():
        tag,*v=line.split()
        assert tag in ("b","q","c")
        add(data,(tag,*map(int,v[:-2])),tuple(map(int,v[-2:])))
    return data


def lookup(data,n,a,u):
    return data["q",n,a,u.numerator,u.denominator]


def valid(item,a,u,out,missing=False):
    j,g=out
    D,k,v,z,p=limits(item,a)
    if missing:
        D=F(item[0],10000)
    if j<0:
        raise ValueError("unresolved")
    w=8*u/D
    f,d=slope(j,v,z)
    if not (w<=F(j,N)<1 and w-p*w*w+F(f,H)<=F(j,N) and d<H and
            g==floor(4*k*(1-F(d,H)),B)):
        raise ValueError("invalid certificate")


def negative(data,items):
    item=next(x for x in items if x[0]==23898)
    n=item[0]
    u=F(n,1000000)
    j,g=lookup(data,n,2,u)
    reject("free cost",valid,item,2,u,(j,g//4))
    reject("radius",valid,item,2,u,(0,g))
    # An unjustified d=1 allows a smaller radius. Use the first
    # j with this weaker input and check the real condition.
    D,k,v,z,p=limits(item,2)
    w=8*u/F(n,10000)
    i=ceil(w,N)
    while w-p*w*w+F(slope(i,v,z)[0],H)>F(i,N):
        i+=1
    d=slope(i,v,z)[1]
    out=(i,floor(4*k*(1-F(d,H)),B))
    valid(item,2,u,out,True)
    reject("missing denominator",valid,item,2,u,out)
    # Check equality to exact outward values for the two nonconstant terms.
    e=0
    key=("c",0,e)
    reject("adjoint",match,{key:data[key]},{key:second(e,True).as_integer_ratio()})
    key=("b",5500)
    f,d=data[key]
    R=F(5500,N)
    q=R**2/2+R**3/3+high_tail(5500)/8
    assert floor(q,H)<f
    reject("wrong rounding",match,{key:data[key]},{key:(floor(q,H),d)})
    reject("cubic",match,{key:data[key]},{key:(ceil(q-R**3/3,H),d)})


def verify(dst):
    items=cases(dst)
    data=read(dst/"producer.txt")
    match(data,read(dst/"independent.txt"))
    match(data,dict(rows(items)))
    top={}
    bets=[True]*5
    print("universal",data["b",5500],data["b",4000])
    for item in items:
        n=item[0]
        t=F(n,10000)
        accepted=[]
        for a in range(3):
            good=set()
            for u in grid(n):
                out=lookup(data,n,a,u)
                if out[0]>=0:
                    valid(item,a,u,out)
                    good.add(u)
                    if n:
                        assert u!=t*t
                else:
                    assert out==(-1,0)
            assert list(sorted(good))==grid(n)[:len(good)]
            if accepted:
                bets[4]&=accepted[-1].issubset(good)
            accepted.append(good)
            top[n,a]=max(i for i in range(451) if F(i,1000) in good)
            if n and a==0:
                bets[0]&=t/(64*ceil(6*(1+t),1)) in good and t/(4*(t+6)) in good
        print("n",n,"reach",*(top[n,a] for a in range(3)))
        if n:
            for s in [F(1,i) for i in (100,25,20)]:
                print("s",n,s,*lookup(data,n,2,s*t))
        for u in (F(1,256),F(1,8),F(1,4),F(19,50),F(39,100)):
            print("u",n,u,*lookup(data,n,2,u))
        if n==23898:
            bets[1]&=(t/25 in good and lookup(data,n,2,t/100)[1]>5*B//2
                      and t/20 not in good)
        if n>=160000:
            bets[4]&=F(1,4) in good
    bets[2]&=(380<=top[2560000,2]<400 and top[2560000,0]<260)
    bets[3]&=(top[0,2]==390 and top[0,1] in (374,375) and top[0,0]<=252)
    print("records",len(data),"predictions",*map(int,bets))
    negative(data,items)


if __name__=="__main__":
    assert __debug__
    action,dst=sys.argv[1:]
    {"create":create,"verify":verify}[action](Path(dst))
