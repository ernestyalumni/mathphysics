"""Pinned magnetic trace inputs and directed one-link bridge estimates."""
from math import comb
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"magnetic"))
from response import (F,Q,TUPLES,DOUBLE,pin,add,down,up,match,reject,
                      series,load_report)
from continuation import hyper,tails,supports,decide

GRID=(0,1,3,10,20,30,40,50,75,100,200,300,500,750,1000,1250,1500,
      2000,2500,3000,3500,4000,4500,5000,6000,7500,10000)
HASH="48bddcdaddd59754daa52f6b2686452ffeedcd91fe97c0bb9551d5167b5cf682"


def cases(dst):
    m=dst.parent/"magnetic"
    assert pin(m/"basis.txt",HASH)==pin(m/"other-basis.txt",HASH)
    raw=load_report(m/"basis.txt")
    s=dst.parent/"all-spin"
    coef=series(s/"producer.txt")
    assert coef==series(s/"independent.txt")
    for n,q in TUPLES:
        l,u,k,j=raw["basis",n,q,8]
        assert 0<l<=u and 0<k<=j
        h=tuple(coef[n,r][0] for r in range(7))
        assert h[0]==Q and all(x>y>0 for x,y in zip(h,h[1:]))
        yield n,q,l,u,k,j,coef[n,5][1],*h


def gamma(q,A,h,wrong=False):
    r=tuple(min(F(1),F(z+1,Q)) for z in h)
    a=F(A,Q)
    d=sum((i+1)**(1 if wrong else 2)*r[i]**q for i in range(1,6))
    d+=a*r[6]**(q-1)
    if d>=1:
        return F(1)
    total=F(0)
    for lag in range(q//2+1):
        m=q-lag
        v=a*r[6]**(m-1)*r[5]**lag/4
        for i in range(6):
            # Factor the power of the initial spin out of the two channels.
            lower=i*r[i-1]**lag if i else 0
            upper=(i+2)*r[i+1]**lag
            v+=F(i+1,8)*r[i]**m*(lower+upper)
        total+=(1 if lag in (0,q//2) else 2)*v
    return min(F(1),total/(q*(1-d)))


def coeff(a,b,square=False,degree_fault=False):
    # Degree four Bernstein coefficients of 1+a v+b v^2 or its square.
    c,d,e,f=(2*a,a*a+2*b,2*a*b,b*b) if square else (a,b,0,0)
    return tuple(1+c*i/4+d*i*(i-1)/(6 if degree_fault else 12)
                 +F(comb(i,3),4)*e+f*int(i==4) for i in range(5))


def compare(short,long,degree_fault=False):
    z,w,l,h=short
    x,y,j,k=long
    d0=coeff(*l,True,degree_fault)
    d1=coeff(*h,True)
    n0=coeff(*j)
    n1=coeff(*k)
    lo=[x/w**2*a/b for a,b in zip(n0,d1)]
    hi=[y/z**2*a/b for a,b in zip(n1,d0)]
    # Dividing the difference by v drops its zero constant Bernstein
    # coefficient and multiplies entry i (1..4) by the positive 4/i.
    sign=1 if all(a>b for a,b in zip(d0[1:],n1[1:])) else (
        -1 if all(a<b for a,b in zip(d1[1:],n0[1:])) else 0)
    point=(down(lo[-1]),up(min(F(1),hi[-1])))
    return (*point,*decide(min(lo),min(F(1),max(hi))),sign)


def evaluate(dst):
    hist=supports(dst)
    rows={}
    intervals={}
    for n,q,l,u,k,j,A,*h in cases(dst):
        a,b=k/u,j/l
        mu=min(F(1),b/(12*q*q))
        g=gamma(q,A,h)
        assert 0<mu<=1 and a/(12*q*q)<=g<=1
        add(rows,("constants",n,q),(up(mu),up(g)))
        for i in GRID:
            x=F(q*i,100000)
            y=(x/q)**2
            r=tails(hist,x)[0]
            d=24*(hyper(x,False)-1-x*x/2)
            t0=mu*r
            t1=mu*(d+g*(r-d))
            assert 0<=d<=r and 0<=t1<=t0
            add(rows,("error",n,q,i),(up(t0),up(t1)))
            for v,t in enumerate((t0,t1)):
                add(intervals,(n,q,i,v),(l,u,(a*y,(a*y)**2/6),(b*y,t)))
    for n,q in DOUBLE:
        for i in GRID:
            for v in range(2):
                row=compare(intervals[n,q,i,v],intervals[n,2*q,i,v])
                assert row[2]<=row[0]<=row[1]<=row[3]
                if not i:
                    assert row[-1]==0
                add(rows,("bound",n,q,i,v),row)
    return rows,intervals


def read(path):
    out={}
    for line in path.read_text().splitlines():
        tag,*fields=line.split()
        x=tuple(map(int,fields))
        k={"constants":2,"error":3,"bound":4}[tag]
        add(out,(tag,*x[:k]),x[k:])
    return out


def verify(dst):
    assert (dst/"input.txt").read_text()==contract(dst)
    a=read(dst/"producer.txt")
    b=read(dst/"independent.txt")
    match(a,b)
    c,intervals=evaluate(dst)
    match(a,c)
    print("matched",len(a),"records")
    n,q=23898,6
    h=supports(dst)
    _,_,l,u,k,j,A,*r=next(t for t in cases(dst) if t[:2]==(n,q))
    key=("constants",n,q)
    reject("spin dimension",match,{**a,key:(a[key][0],up(gamma(q,A,r,True)))},b)
    key=("error",n,q,1000)
    wrong=up(j/l/(12*q*q)*gamma(q,A,r)*tails(h,F(q,100))[0])
    reject("absent single-face term",match,{**a,key:(a[key][0],wrong)},b)
    reject("lost overlap control",match,{**a,key:(a[key][0],)*2},b)
    key=("bound",n,q,1000,1)
    wrong=compare(intervals[n,q,1000,1],intervals[n,2*q,1000,1],True)
    reject("Bernstein degree",match,{**a,key:wrong},b)
    key=("bound",n,q,1,1)
    reject("sign",match,{**a,key:(*a[key][:-1],-a[key][-1])},b)

    def reach(n,q,v,pos):
        first=a["bound",n,q,1 if pos==6 else 0,v][pos]
        x=0
        for i in GRID[1:]:
            if not first or a["bound",n,q,i,v][pos]!=first:
                break
            x=i
        return first,x
    for n,q in DOUBLE:
        for v in (0,1):
            print("reach",n,q,v,*(reach(n,q,v,pos) for pos in (4,5,6)))
    for n,q in TUPLES:
        print("constants",n,q,*a["constants",n,q])
    def hit(n,q,i,v,pos):
        return a["bound",n,q,i,v][pos]
    print("C4-1",hit(23898,6,10,0,6)==1 and hit(23898,6,100,0,6)==0)
    print("C4-2",hit(23898,6,30,1,6)==1)
    print("C4-3",hit(23898,6,3000,1,5)==1 and
          reach(23898,6,1,5)[1]>reach(23898,6,0,5)[1])
    print("C4-4",hit(23898,4,3000,1,4)==-1)
    print("C4-5",hit(40000,8,1500,1,5)==-1)
    print("C4-6",a["constants",23898,12][1]<10**19 and
          a["constants",23898,2][1]==10**20)


def contract(dst):
    return "".join(" ".join(map(str,row))+"\n" for row in cases(dst))


if __name__=="__main__":
    assert __debug__
    dst=Path(sys.argv[2])
    if sys.argv[1]=="create":
        (dst/"input.txt").write_text(contract(dst))
        for key,value in evaluate(dst)[0].items():
            print(*key,*value)
    elif sys.argv[1]=="verify":
        verify(dst)
    else:
        raise ValueError("create or verify")
