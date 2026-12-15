"""Integer reconstruction, interval Hankel pencils and global spectral accounting."""
import csv
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import product
from math import isqrt,prod
from pathlib import Path
import sys

QS=(10,4,3,2)
WIDTHS=(4,8,16,32,64)
PERIODS=(2,4,6)
HEIGHTS=(-2,-4,-6,1,2,3,4,5)
METHODS=("P0","P1","P2","K1","K2")
CHECK=65521
REPORT=10**14
ROOT=1<<164
HIGH=1<<608
A_SHA="7c36bc453dc3bfd5f535872a8f7b47ad4ddc3fd4c7db9eac1658c7535a58ed88"


def up(x,d):
    return -((-x)//d)


def prime(p):
    return p>=2 and not any(p%i==0 for i in range(2,isqrt(p)+1))


def bound(q,n,L):
    return 4*(20*q*q)**(abs(n)*L)


@lru_cache(None)
def moduli(q,n):
    a=1
    p=(1<<20)-1
    vals=[]
    while a<=bound(q,n,64):
        if prime(p):
            assert CHECK<p<1<<20
            vals.append(p)
            a*=p
        p-=2
    return tuple(vals)


def shape(q,n,L):
    return 1 if n<0 else 2+L//2


def residues(path):
    data={}
    for line in path.read_text().splitlines():
        q,p,n,L,*v=map(int,line.split())
        k=q,n,L,p
        if len(v)!=shape(q,n,L) or k in data or not all(0<=a<p for a in v):
            raise ValueError(("residue fields",k))
        data[k]=tuple(v)
    return data


def keys(table,spare=False):
    expected={(q,n,L,p) for q,n,L in product(QS,HEIGHTS,WIDTHS)
              for p in ((CHECK,) if spare else moduli(q,n))}
    if set(table)!=expected:
        raise ValueError(("residue keys",len(table),len(expected)))


def reconstruct(table):
    keys(table)
    data={}
    for q,n in product(QS,HEIGHTS):
        primes=moduli(q,n)
        d=prod(primes)
        assert d>bound(q,n,64)
        basis=[d//p*pow(d//p,-1,p) for p in primes]
        for L in WIDTHS:
            rows=[table[q,n,L,p] for p in primes]
            coeff=tuple(sum(a*b for a,b in zip(x,basis))%d for x in zip(*rows))
            assert all(0<=t<=bound(q,n,L) for t in coeff)
            assert all(tuple(v%p for v in coeff)==row for row,p in zip(rows,primes))
            data[q,n,L]=coeff
    return data


def crosscheck(data,spare):
    keys(spare,True)
    if not prime(CHECK):
        raise RuntimeError("not a prime")
    for q,n,L in product(QS,HEIGHTS,WIDTHS):
        if tuple(t%CHECK for t in data[q,n,L])!=spare[q,n,L,CHECK]:
            raise ValueError(("extra prime",q,n,L))


def prior(data,path,sfactor=1):
    assert sha256(path.read_bytes()).hexdigest()==A_SHA
    old={}
    with path.open() as f:
        for row in csv.DictReader(f):
            old[int(row["q"]),int(row["depth"])]=row
    for q in QS:
        b=(5*q*q)**4*sfactor
        for p in (2,4):
            if Q(data[q,-p,4][0],b**p)!=Q(old[q,0]["S"+str(p)]):
                raise ValueError("width-four scaling")
        prof=[(1,1,1),(1,-1,1),(1,0,-1)]
        M=[(Q(1),)*4]
        for n in range(1,6):
            a,x,y,z=data[q,n,4]
            M.append((Q(a,b**n),*(Q(i*x+2*j*y+k*z,b**n) for i,j,k in prof)))
        for j in range(3):
            for i,name in enumerate(("vac","k0","kpi","khalf")):
                if Q(old[q,j][name])!=M[2*j+1][i]/M[2*j][i]:
                    raise ValueError(("width-four trial",q,j,name))


@lru_cache(None)
def cosine(k,L):
    k%=L
    k=min(k,L-k)
    if k==0:
        return HIGH,HIGH
    if 2*k==L:
        return -HIGH,-HIGH
    if 4*k==L:
        return 0,0
    if 4*k>L:
        a,b=cosine(L//2-k,L)
        return -b,-a
    a,b=cosine(k,L//2)
    lo=(HIGH+a)*HIGH//2
    hi=(HIGH+b)*HIGH//2
    return isqrt(lo),isqrt(hi-1)+1


def moments(data,q,L,k,scale):
    vals=[(HIGH,HIGH)]
    c=(5*q*q)**L*scale
    for n in range(1,6):
        v,*r=data[q,n,L]
        if k==-1:
            a=b=HIGH*v
        else:
            a=b=0
            for d,h in enumerate(r):
                lo,hi=cosine(k*d,L)
                mult=1 if d in (0,L//2) else 2
                a+=mult*lo*h
                b+=mult*hi*h
        vals.append((a//(c**n),up(b,c**n)))
    return vals


def pd(x,size,off):
    # Strict leading minors of a symmetric Hankel matrix plus off I.
    a=x[0]+off
    if a<=0 or size==1:
        return a>0
    b=x[1]
    d=x[2]+off
    f=a*d-b*b
    if f<=0 or size==2:
        return f>0
    c=x[2]
    e=x[3]
    g=x[4]+off
    return f*g+c*(2*b*e-c*d)-a*e*e>0


def sign_pd(lo,hi,size):
    # Bound the row-sum norm of the perturbation around an integer midpoint.
    x=[(l+h)//2 for l,h in zip(lo,hi)]
    radius=size*max(h-m for h,m in zip(hi,x))
    if pd(x,size,-radius):
        return 1
    if not pd(x,size,radius):
        return -1
    return 0


def channel(m,method,scale):
    dep=int(method[1])
    if method[0]=="P":
        a,b=m[2*dep]
        l,h=m[2*dep+1]
        assert 0<a<=b
        low,high=min(l*scale*ROOT//d for d in (a,b)),max(up(h*scale*ROOT,d) for d in (a,b))
    else:
        size=dep+1
        lo,hi=zip(*m[:2*size])
        assert sign_pd(lo[:-1],hi[:-1],size)==1
        base=scale*ROOT
        def test(r):
            x,y=(lo,hi) if r>=0 else (hi,lo)
            return sign_pd([r*t-base*s for t,s in zip(x,hi[1:])],
                           [r*t-base*s for t,s in zip(y,lo[1:])],size)
        low,high=-base,base
        assert test(low)==-1 and test(high)==1
        while high-low>2:
            mid=(low+high)//2
            s=test(mid)
            if s==1:
                high=mid
            elif s==-1:
                low=mid
            else:
                assert test(mid-1)==-1 and test(mid+1)==1
                low,high=mid-1,mid+1
    assert low<=high and high-low<=2
    if high<0:
        return -high,-low
    return max(0,low),max(-low,high)


def quotient(a,b):
    l,h=a
    r,s=b
    assert 0<=l<=h and 0<r<=s
    return ROOT*l//s,up(ROOT*h,r)


def complement(x):
    return ROOT-x[1],ROOT-x[0]


def summarize(vals,p,L,q,trace,bad_mult=False):
    chan=range(-1,L//2+1)
    def weight(k):
        if k==-1:
            return 1
        if bad_mult:
            return 1
        return 3 if k in (0,L//2) else 6
    den=trace*ROOT**p
    mul=(5*q*q)**(p*L)*ROOT
    def normal(a,b):
        return a*mul//den,up(b*mul,den)
    x=normal(*(v**p for v in vals[-1]))
    y=normal(*(max(vals[k][j] for k in chan if k>=0)**p for j in (0,1)))
    z=normal(*(sum(weight(k)*vals[k][j]**p for k in chan) for j in (0,1)))
    assert 0<x[0]<=z[1] and 0<=z[0]<=ROOT
    z=z[0],min(z[1],ROOT)
    D=complement(z)
    U=tuple(max(3*(x[i]+D[i]),3*y[i]+D[i]) for i in (0,1))
    V=tuple(max(3*D[i],3*y[i]+D[i]) for i in (0,1))
    lo=quotient(tuple(3*a for a in y),U)
    hh=quotient(V,tuple(3*max(x[i],y[i]) for i in (0,1)))
    hi=tuple(min(ROOT,j) for j in hh)
    assert lo[0]<=hi[1]
    base=quotient(tuple(3*a for a in x),U)
    e=96//p
    deficit=complement((base[0]**e//ROOT**(e-1),min(ROOT,up(base[1]**e,ROOT**(e-1)))))
    return x,y,z,D,lo,hi,deficit


def floor_out(x):
    return x[0]*REPORT//ROOT


def outputs(items):
    for l,h in items:
        assert 0<=l<=h and (h-l)*10**16<ROOT
    return tuple(up(h*REPORT,ROOT) if i in (3,5,6) else l*REPORT//ROOT
                 for i,(l,h) in enumerate(items))


def reduce(data,record):
    for q,n,L in product(QS,HEIGHTS,WIDTHS):
        record(("raw",q,n,L),data[q,n,L])
    groups={}
    for q,L in product(QS,WIDTHS):
        channels={s:{} for s in METHODS}
        s2=Q(data[q,-2,L][0],(5*q*q)**(2*L))
        scale=1
        while scale*scale<=s2:
            scale*=2
        for k in range(-1,L//2+1):
            m=moments(data,q,L,k,scale)
            for method in METHODS:
                cell=channel(m,method,scale)
                assert (cell[1]-cell[0])*10**16<ROOT
                record(("channel",q,L,method,k),(floor_out(cell),))
                channels[method][k]=cell
        if q!=2:
            for x,y in (("P0","P1"),("P1","P2"),("P1","K1"),("P2","K2"),("K1","K2")):
                assert all(channels[x][k][0]<=channels[y][k][1] for k in channels[x])
        for method,p in product(METHODS,PERIODS):
            row=summarize(channels[method],p,L,q,data[q,-p,L][0])
            record(("summary",q,L,method,p),outputs(row))
            groups[q,L,method,p]=row
    return groups

def reports(path):
    out={}
    for ln in path.read_text().splitlines():
        tag,*f=ln.split()
        if tag=="raw":
            k=tag,*map(int,f[:3])
            t=tuple(map(int,f[3:]))
        else:
            k=tag,int(f[0]),int(f[1]),f[2],int(f[3])
            t=tuple(map(int,f[4:]))
        if k in out:
            raise ValueError(("duplicate",k))
        out[k]=t
    return out


def same(a,b):
    if set(a)!=set(b):
        raise ValueError("analysis keys")
    for k,r in a.items():
        s=b[k]
        tol=int(k[0]!="raw")
        if len(r)!=len(s) or any(abs(u-v)>tol for u,v in zip(r,s)):
            raise ValueError(("disagree",k,r,s))


def reject(name,func,*args):
    try:
        func(*args)
    except ValueError:
        print("rejected",name)
    else:
        raise AssertionError(("fault missed",name))


def decisions(res):
    def lt(x,y):
        if x[1]<y[0]:
            return True
        if x[0]>=y[1]:
            return False
        return None
    def report(k,answers):
        verdict=False if False in answers else "INCONCLUSIVE" if None in answers else True
        print("A2-"+str(k),verdict)
    for q,L,p in product((3,4,10),WIDTHS,PERIODS):
        for a,b in (("P0","P1"),("P1","P2"),("P1","K1"),("P2","K2"),("K1","K2")):
            assert res[q,L,a,p][2][0]<=res[q,L,b,p][2][1]
    def d(q,L,method,p):
        return res[q,L,method,p][3]
    report(1,[lt(tuple(10*i for i in d(4,64,"K2",6)),d(4,64,"P0",6))])
    report(2,[lt(d(q,L,"K2",6),d(q,L,"P2",6)) for q,L in product((3,4,10),WIDTHS[1:])])
    report(3,[lt((ROOT//2,)*2,d(4,64,"K2",2))])
    cell=res[10,64,"K2",6]
    report(4,[lt(cell[5],(ROOT,)*2),lt(tuple(100*i for i in cell[6]),(ROOT,)*2)])
    report(5,[True if res[3,64,"K2",6][5][0]==ROOT else
              False if res[3,64,"K2",6][5][1]<ROOT else None])
    report(6,[lt((ROOT,)*2,tuple(10**6*i for i in res[4,L,"K2",6][6])) for L in (32,64)])
    for q,L,method,p in product(QS,(4,32,64),("P0","P2","K2"),PERIODS):
        print("case",q,L,method,p,*outputs(res[q,L,method,p]))


def verify(folder):
    a=residues(folder/"desktop.txt")
    b=residues(folder/"laptop.txt")
    if a!=b:
        raise ValueError("device mismatch")
    print("device rows",len(a),"residues",sum(map(len,a.values())))
    s=residues(folder/"cpu.txt")
    data=reconstruct(a)
    crosscheck(data,s)
    print("spare prime",CHECK,"records",len(s),"fields",sum(map(len,s.values())))
    path=folder.parent/"adaptive"/"raw.csv"
    prior(data,path)
    print("width-four S2 S4 and 48 prior quotients matched")
    out={}
    res=reduce(data,lambda k,v:out.__setitem__(k,v))
    same(out,reports(folder/"producer.txt"))
    alt=reports(folder/"independent.txt")
    same(out,alt)
    print("matched",len(out),"records, largest last-unit difference",
          max(abs(x-y) for k in out for x,y in zip(out[k],alt[k])))
    w=a.copy()
    del w[next(iter(w))]
    reject("deleted prime entry",keys,w)
    bad=(4,3,8)
    v=data[bad]
    reject("boundary change",crosscheck,{**data,bad:(v[0],v[1]+1,*v[2:])},s)
    reject("wrong local scaling",prior,data,path,2)
    z=("summary",4,8,"P0",2)
    x=out[z]
    vals={k:channel(moments(data,4,8,k,1),"P0",1) for k in range(-1,5)}
    wrong=outputs(summarize(vals,2,8,4,data[4,-2,8][0],True))
    reject("wrong triplet multiplicity",same,{**out,z:wrong},alt)
    reject("missing loss",same,{**out,z:(*x[:3],0,*x[4:])},alt)
    decisions(res)


if __name__=="__main__":
    assert __debug__
    mode=sys.argv[1]
    if mode=="primes":
        for q,n in product(QS,HEIGHTS):
            for p in moduli(q,n):
                print(q,n,p)
    elif mode=="produce":
        d=reconstruct(residues(Path(sys.argv[2])))
        reduce(d,lambda key,v:print(*key,*v))
    elif mode=="verify":
        verify(Path(sys.argv[2]))
    else:
        raise ValueError("primes, produce or verify")
