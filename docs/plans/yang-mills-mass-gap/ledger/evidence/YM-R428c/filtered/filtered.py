"""Trace tail and vacuum-power bias for rank-thirteen channel filters."""
from functools import lru_cache
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"magnetic"))
from response import F,pin,add,match,reject,C_SHA,M_SHA,down,up
from continuation import hyper,supports

GAP="e67a98e7644308f4d7e6e9f25b01a125b069cfe3550d61b219f153d4546bd222"
UNIT=10**24
TICK=10**40
MS=(2,4,6,8,12,16)
TIMES=(*MS,32,64,256,1024,16384,1000000)
JS=(0,1,2,3,4,6,8,10,12)
BASE=(0,100,1000,2000,3000)
TRIALS={5450:(*BASE,10000),23898:(*BASE,4000,5000),40000:BASE}
COUNT=(1,3,6,3)
MOMENT=(F(6),F(13,2),F(6),F(11,2))
MODES=(4,2,0,-2)


def inputs(dst):
    ids={}
    traces={}
    modes={}
    root=dst.parent/"cube"
    for line in pin(root/"metadata.txt",M_SHA):
        j,n,m,k,*rest=map(int,line.split())
        if n in TRIALS and k==9:
            add(ids,j,(n,m))
    seq=pin(root/"producer.txt",C_SHA)
    assert seq==pin(root/"independent.txt",C_SHA)
    for line in seq:
        if line.startswith("trace "):
            j,l,u,_,x,r=map(int,line.split()[1:])
            if j in ids:
                assert 0<l<=u and 0<x<r<UNIT
                add(traces,ids[j],(l,u,x,r))
    assert set(traces)=={(n,m) for n in TRIALS for m in MS}
    root=dst.parent/"gap"
    seq=pin(root/"producer.txt",GAP)
    assert seq==pin(root/"independent.txt",GAP)
    for line in seq:
        if line.startswith("mode "):
            n,i,d,l,u=map(int,line.split()[1:])
            if i in TRIALS.get(n,()):
                assert 0<l<=u
                add(modes,(n,i,d),(l,u))
    assert len(modes)==len(MODES)*sum(map(len,TRIALS.values()))
    return traces,modes


def contract(dst):
    rows=[]
    for tag,items in zip(("trace","mode"),inputs(dst)):
        for key,row in sorted(items.items()):
            rows.append(" ".join(map(str,(tag,*key,*row)))+"\n")
    return "".join(rows)


def divide(a,b,high):
    return (a+(b-1 if high else 0))//b


@lru_cache(None)
def dp(value,q,high):
    assert 0<=value<=1 and q>=0
    v=divide(TICK*value.numerator,value.denominator,high)
    u=TICK
    while q:
        if q%2:
            u=divide(u*v,TICK,high)
        q//=2
        if q:
            v=divide(v*v,TICK,high)
    return F(u,TICK)


@lru_cache(None)
def closed(hist,u):
    c=hyper(u,False)
    s=hyper(u,True)
    return sum(w*c**(24-k)*s**k for k,w in enumerate(hist) if w)


def mask(value):
    return sum(1<<j for j in range(4) if value*1000**(1+j)<=1)


@lru_cache(None)
def deficit(a,b,c,k,g,j,wrong=False):
    # Use the even terms of the two-conjugate binomial expansion.
    from math import comb
    assert b>=a>=c>=1>k>0
    D=(b-c)/(c-k)
    t=a/k
    if g:
        x=t if wrong else 2*t-1
        r=sum(comb(j,2*n)*x**(j-2*n)*(x*x-1)**n for n in range(j//2+1))
    else:
        r=t**j
    assert r>=1
    return min((b-c)/b,D/(r*r+D))


def evaluate(dst,trial=None,fault=None):
    hist=supports(dst)
    if fault=="surface":
        hist=hist[:4]+(hist[4]-1,)+hist[5:]
    counts=(1,3,3,3) if fault=="multiplicity" else COUNT
    traces,modes=inputs(dst)
    result={}
    for n in TRIALS:
        x,r=map(lambda h:F(h,UNIT),traces[n,2][2:])
        cells={}
        for m in MS:
            l,u,x0,r0=(F(h,UNIT) for h in traces[n,m])
            assert (x0,r0)==(x,r)
            cells[m]=(max(F(0),l-1-12*r**m),u-1-12*x**m)
            assert 0<=cells[m][0]<=cells[m][1]
        for i in TRIALS[n]:
            if trial and (n,i)!=trial[:2]:
                continue
            s=F(i,100000)
            y=s*s
            z=24*s
            P=hyper(z,False)+hyper(z,True)
            k=(r*r*P,)+(r*P,)*3
            assert 0<k[0]<k[1]<1
            a,b=zip(*(tuple(1+y*F(h,TICK) for h in modes[n,i,d]) for d in MODES))
            w=tuple(1+y*v/2 for v in MOMENT)
            rl=(F(1),)+tuple(x*l/b[0] for l in a[1:])
            rh=(F(1),)+tuple(min(r*P,r*u/a[0]) for u in b[1:])
            assert all(0<v<=u<=1 for v,u in zip(rl,rh))
            extra=(F(1713,16)*(hyper(z,False)-1-z*z/2)/(576*z*z) if z else F(0))
            J=1+y*(3+extra)
            for q in TIMES:
                if trial and q!=trial[2]:
                    continue
                lo=sum(v*dp(t,q,False) for v,t in zip(counts,rl))
                wt=tuple(v*dp(t,q,True) for v,t in zip(counts,rh))
                hi=sum(wt)
                ends=[(cells[m][1]*dp(k[0]/a[0],q-m,True)/a[0]**m,m)
                      for m in MS if m<=q]
                top=min(v*closed(hist,m*s) for v,m in ends)
                control=min(v*P**m for v,m in ends)
                low=cells[q][0]/(P*b[0])**q if q in cells else F(0)
                assert 0<=low<=top<=control and 1<=lo<=hi
                optimal=top/(lo+top)
                bare=1-dp(min(F(1),J/a[0]),q,True)
                add(result,("tail",n,i,q),(down(low/(hi+low)),up(optimal),
                    up(control/(lo+control)),down(bare),mask(optimal)))
                for h,seed in enumerate((w,a)):
                    for g in range(2):
                        for j in JS:
                            times=1 if fault=="period" else q
                            delta=tuple(min(F(1),times*deficit(l,u,c,v,g,j,
                                fault=="argument")) for l,u,c,v in zip(a,b,seed,k))
                            W=sum(t*v for t,v in zip(wt,delta))
                            avg=min(F(1),W/lo)
                            total=min(F(1),(top+W)/(lo+top))
                            assert 0<=avg<=total and optimal<=total<=1
                            if h==j==0 and bare>delta[0]:
                                raise ValueError("vacuum lower exceeds upper")
                            vals=(delta[0],avg,total)
                            add(result,("loss",n,i,q,h,g,j),
                                (*map(up,vals),*map(mask,vals)))
    return result


def read(path):
    ans={}
    for line in path.read_text().splitlines():
        tag,*v=line.split()
        i={"tail":3,"loss":6}[tag]
        z=tuple(map(int,v))
        add(ans,(tag,*z[:i]),z[i:])
    return ans


def verify(dst):
    assert contract(dst)==(dst/"input.txt").read_text()
    a=read(dst/"producer.txt")
    b=read(dst/"independent.txt")
    match(a,b)
    match(a,evaluate(dst))
    print("matched",len(a),"records")
    one=(23898,1000,6)
    sub={k:v for k,v in b.items() if k[1:4]==one}
    for fault in ("surface","multiplicity","period","argument"):
        reject(fault,lambda:match(evaluate(dst,one,fault),sub))

    def first(n,i,q,h,g,bit,component=2):
        return next((j for j in JS if a["loss",n,i,q,h,g,j][3+component]&(1<<bit)),99)
    for n in TRIALS:
        for i in TRIALS[n]:
            for q in TIMES:
                for j in JS:
                    bare=a["loss",n,i,q,0,0,j]
                    new=a["loss",n,i,q,1,1,j]
                    assert all(l<=u for l,u in zip(new[:3],bare[:3]))
                    if not i:
                        assert new[:2]==bare[:2]==(0,0)
                print("degrees",n,i,q,*(first(n,i,q,h,g,v)
                    for h,g in ((0,0),(1,0),(1,1)) for v in range(4)))
                if (n,i) in ((23898,1000),(23898,4000),(40000,2000)):
                    print("loss",n,i,q,*a["tail",n,i,q],"bare",
                          *a["loss",n,i,q,0,0,0][:3],"adapt",
                          *(a["loss",n,i,q,1,1,j][2] for j in (0,1,2,4,6)))
    n=23898
    l,u,c,_,_=a["tail",n,1000,6]
    print("C6-1",l>10**13,c>3*u,first(n,1000,12,1,1,2)<99)
    print("C6-2",a["tail",n,1000,1000000][3]>9*10**19,
          first(n,1000,1000000,1,1,1)<=4,first(n,1000,1000000,1,1,2)<=6)
    print("C6-3",first(n,4000,64,1,1,2)<first(n,4000,64,1,0,2))
    print("C6-4",a["tail",40000,2000,8][1]>10**14,
          first(40000,2000,64,1,1,1)<=6)
    print("C6-5",True)
    print("C6-6",*(bool(a["loss",n,1000,2,0,0,0][3]&1)
          and not bool(a["loss",n,1000,1000000,0,0,0][3]&1) for n in TRIALS))


if __name__=="__main__":
    assert __debug__
    dst=Path(sys.argv[2])
    if sys.argv[1]=="create":
        (dst/"input.txt").write_text(contract(dst))
        for key,row in evaluate(dst).items():
            print(*key,*row)
    elif sys.argv[1]=="verify":
        verify(dst)
    else:
        raise ValueError("create or verify")
