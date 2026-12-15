"""Full Wilson cost after shifting the plaquette means. Exact arithmetic only."""
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from walks import N,EVEN,DEGREES,records,colors
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"wilson"))
from bounds import h, determinant, bound as prior

GRID=(0,100,300,395,450,500,523,545,550,575,600,610,620,630,640,650,675,700,725,750)
SCALE=10**15


def up(q):
    return -(-q.numerator*SCALE//q.denominator)


def read(table):
    out={}
    for line in table.read_text().splitlines():
        tag,*values=line.split()
        sizes={"degree":(1,8),"pair":(2,6),"row":(1,8),"edge":(1,3)}
        keysize,size=sizes[tag]
        assert len(values)==keysize+size
        num=tuple(map(int,values))
        key=(tag,*num[:keysize])
        assert key not in out
        out[key]=num[keysize:]
    return out


def tail(v,i):
    t,a,b=v
    if i==0:
        return Q(t)
    if i==1:
        return min(Q(t),Q(a))
    return min(Q(t),Q(a,i),Q(b,i*(i-1)))


def weights(v,s):
    assert min(v)>=0 and s>0
    u=[tail(v,i) for i in range(s+1)]+[Q(0)]
    assert u[0]==v[0]
    for i in range(s+1):
        w=u[i]-u[i+1]
        assert w>=0
        if w:
            yield i,w


def collate(data):
    assert len(data)==len(EVEN)+len(DEGREES)**2
    mass={n:sum(data["degree",n]) for n in EVEN}
    assert mass[0]==1 and mass[2]==0 and mass[4]==960
    assert data["degree",4]==(768,64,64,0,64,0,0,0)
    wh,hh,ph=defaultdict(Q),defaultdict(Q),defaultdict(Q)
    for n,m in product(DEGREES,repeat=2):
        v=data["pair",n,m]
        assert v==data["pair",m,n] and min(v)>=0
        assert v[0]==sum(x*y for x,y in zip(data["degree",n],data["degree",m]))
        assert v[3]==data["degree",n][0]*data["degree",m][0]
        if m==4:
            continue
        if n==4:
            for i,a in weights(v[3:],m):
                ph[m,(m-i+3)//4,max(0,4-i)]+=a/4
            triple=[x-y for x,y in zip(v[:3],v[3:])]
            dest=wh
        else:
            triple=v[:3]
            dest=hh
        # q >= ceil((n+m-2O)/4). For q at most q0, O >= (n+m)/2-2q0.
        half=(n+m)//2
        highest=(half+1)//2
        last=Q(0)
        for q in range(highest+1):
            uu=tail(triple,max(0,half-2*q))
            assert uu>=last
            dest[n+m,q]+=uu-last
            last=uu
        assert last==triple[0]
    return mass,ph,wh,hh


def controls(b):
    x,r,y=h(b),h(4*b),h(3*b)
    u=4*b*r/6
    assert 5*x<1 and r<1 and y<1
    delta={}
    for j in range(1,5):
        c=y**j
        z=x*c
        denom=2*(1-z)**3-1-z
        assert denom>0
        delta[j]=2*(c+x*(1-(1-z)**3))/denom
    assert 0<=delta[4]<=delta[3]<=delta[2]<=delta[1]
    V=1+3*u+delta[4]**2
    assert V<=4
    return x,r,u,delta,V


def evaluate(index,terms):
    mass,ph,wh,hh=terms
    x,r,u,d,v=controls(Q(index,1000))
    xx=[x**i for i in range(2*N+1)]
    rr=[r**(2*i) for i in range(N+1)]
    F=sum(mass[n]*xx[n] for n in DEGREES)
    z=determinant(4,x,0)[0]
    R=z-1-F
    assert R>=0
    c0=(1+3*u**4)**2
    sq=192*v*v + v*(2304*d[3]**2+34368*d[4]**2)
    wind=48*c0+192*min(c0,16*rr[4])+528*min(c0,16*rr[8])
    LL=xx[8]*(sq+wind)
    def join(coefs):
        return sum(a*xx[n]*rr[q] for (n,q),a in coefs.items())
    WH,HH=join(wh),join(hh)
    PH=Q(0)
    for (m,q,j),a in ph.items():
        c=v*rr[q]
        if j:
            c=min(c,d[j]**2)
        PH+=a*xx[4+m]*c
    B=R*(2*F+R)
    return (F,R,LL,2*PH,2*WH,HH,B,2*(LL+2*PH+2*WH+HH+B))


def evaluator(path):
    terms=collate(read(path))
    return lru_cache(None)(lambda m:evaluate(m,terms))


def output(fun):
    for m in GRID:
        yield ("row",m,*map(up,fun(m)))
    for den in (45,80):
        a,b=0,751
        while b-a>1:
            c=(a+b)//2
            if fun(c)[-1]*den<1:
                a=c
            else:
                b=c
        assert fun(a)[-1]*den<1 and (b>750 or fun(b)[-1]*den>=1)
        yield ("edge",den,a,up(fun(a)[-1]),up(fun(b)[-1]) if b<=750 else -1)


def emit(path,items):
    with path.open("w") as stream:
        for item in items:
            print(*item,file=stream)


def match(a,b):
    if set(a)!=set(b):
        raise ValueError("wrong keys")
    for k,v in a.items():
        if b[k]!=v:
            raise ValueError((k,v,b[k]))


def verify(folder):
    a=read(folder/"walk.txt")
    b=read(folder/"independent-walk.txt")
    match(a,b)
    c=read(folder/"producer.txt")
    d=read(folder/"independent-cost.txt")
    match(c,d)
    print("matched",len(a),"walk records and",len(c),"cost records")
    fun=evaluator(folder/"walk.txt")
    try:
        colors((0,0,1))
    except ValueError:
        print("rejected wrong coloring")
    else:
        raise AssertionError("coloring")
    no={tuple(r[:3]):tuple(r[3:]) for r in records(True) if r[0]=="pair"}
    wrong=("pair",4,4)
    k=("row",650)
    row=fun(650)
    for tag,control,case in (
        ("same-edge terms",b,{**a,**no}),
        ("merged flux",b,{**a,wrong:(960**2,*a[wrong][1:])}),
        ("mixed terms",d,{**c,k:(*c[k][:-1],up(row[-1]-2*(row[3]+row[4])))}),
        ("infinite tail",d,{**c,k:(*c[k][:-1],up(row[-1]-2*row[6]))})):
        try:
            match(control,case)
        except ValueError:
            print("rejected",tag)
        else:
            raise AssertionError(tag)
    for den in (45,80):
        print("edge",den,*c["edge",den])
    for m in GRID:
        print("cost",m,*c["row",m])
    print("D2-1",c["edge",45][0]>=600)
    print("D2-2",c["edge",80][0]>=580)
    print("D2-3",45*fun(675)[-1]>=1)
    print("D2-4",fun(600)[5]>max(fun(600)[2:4]))
    print("D2-5",fun(600)[6]<Q(1,10000))
    print("D2-6",2*fun(545)[-1]<prior(4,545).D1)
    checks=sorted(set(GRID)|{c["edge",den][0]+i for i in (0,1) for den in (45,80)})
    assert all(all(a<=b for a,b in zip(fun(p),fun(q))) for p,q in zip(checks,checks[1:]))


if __name__=="__main__":
    assert __debug__
    dst=Path(sys.argv[2])
    if sys.argv[1]=="create":
        emit(dst/"walk.txt",records())
        emit(dst/"producer.txt",output(evaluator(dst/"walk.txt")))
    elif sys.argv[1]=="verify":
        verify(dst)
    else:
        raise ValueError("use create or verify")
