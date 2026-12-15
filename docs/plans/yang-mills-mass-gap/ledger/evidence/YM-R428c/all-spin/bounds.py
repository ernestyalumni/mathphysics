"""Directed character tails and fixed-volume cost bounds. Python 3.10+."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import sys

POINTS = ((4,20400),(6,22700),(8,23700),(16,26000),(32,30000),(64,40000),
          (6,23898),(8,24734),(2,0),(2,3520),(2,5450),(2,6000),(2,10000),
          (2,23898),(16,40000),(64,60000),(128,80000))
BUDGETS = (360,10**6,10**10)
UNIT = 10**45
OUT = 10**24
MAX_K = 56
N = 160
M = 224


def floor(t):
    return t.numerator // t.denominator


def ceiling(t):
    return -floor(-t)


def canonical(lo, hi, rounding):
    a, b = rounding(lo * UNIT), rounding(hi * UNIT)
    assert 0 <= lo <= hi and a == b, (a,b)
    return a


def sequence(x, last):
    """Enclose each I_{i+1}/I_1. The free last ratio enters linearly."""
    if not x:
        return [(Q(1), Q(1))] + [(Q(0), Q(0))] * last
    assert 0 < x <= 40 and last+1 < M
    p, q = x.numerator, x.denominator
    ends = []
    for boundary in (0,1):
        # h_j proportional to p^(M-j) I_j. I_{M+1}/I_M is
        # between zero and p/(2(M+1)q) by the Bessel recurrence.
        h = [0]*(M+2)
        h[M],h[M+1] = 2*(M+1)*q, boundary
        for j in range(M-1,0,-1):
            h[j] = 2*(j+1)*q*h[j+1] + p*p*h[j+2]
        ends.append([Q(h[i+1]*p**i,h[1]) for i in range(last+1)])
    # Each quotient is a ratio of affine functions with positive
    # denominator, hence its extrema are attained at the two endpoints.
    return [(min(a,b),max(a,b)) for a,b in zip(*ends)]


@lru_cache(None)
def inputs(n):
    x = Q(n,10000)
    t = sequence(x,N)
    tilted = sequence(5*x, MAX_K+1)
    # The ratio of consecutive (i+1)^2 a_i for i>=N is <= z.
    z = Q((N+2)**2,(N+1)**2)*x/(2*(N+2))
    assert 0 <= z < 1
    weights = [((i+1)**2*a,(i+1)**2*b) for i,(a,b) in enumerate(t)]
    rem = weights[N][1]*z/(1-z)
    # At the central element -I the normalized kernel is 1/C.
    lo = sum(a if i%2==0 else -b for i,(a,b) in enumerate(weights)) - rem
    hi = sum(b if i%2==0 else -a for i,(a,b) in enumerate(weights)) + rem
    assert 0 < lo <= hi
    c = canonical(1/hi,1/lo,ceiling)
    raw = {}
    l, u = Q(0), rem
    for k in range(N,-1,-1):
        if k <= MAX_K:
            raw[k] = (canonical(*t[k],floor),canonical(l,u,ceiling),
                      canonical(*tilted[k+1],ceiling),c)
        l += weights[k][0]
        u += weights[k][1]
    return raw


def dimension(k):
    return (k+1)*(k+2)*(2*k+3)//6


def costs(p,n,k,data,*,endpoints=2,volume=96):
    _,u,v,z = data
    A,B,C = (Q(x,UNIT) for x in (u,v,z))
    R = Q(dimension(k)-1,UNIT) if n else Q(0)
    eta = C*(A+R)
    x = 3*(2*p)**3*A*B**endpoints
    y = 2*p*x
    F = y/(1-y) if y < 1 else None
    if eta >= 1:
        return (x,F,None,None)
    w = min(Q(1),(B+(1+eta)**5-1)/(1-eta)**5)
    H = volume*p**4*(A+R)
    J = volume*p**4*(A*w**endpoints+R)
    assert 0 <= J <= H
    return (x,F,H,J)


def emit(x):
    return -1 if x is None else ceiling(OUT*x)


def produce():
    for p,n in POINTS:
        tab = []
        for k in range(MAX_K+1):
            q = inputs(n)[k]
            cell = costs(p,n,k,q)
            tab.append(cell)
            print("row",p,n,k,*q,*map(emit,cell))
        for d in BUDGETS:
            best = [next((i for i,row in enumerate(tab) if row[j] is not None
                          and d*row[j] <= 1),-1) for j in (1,2,3)]
            print("sel",p,n,d,*best)


def parse(path):
    store = {}
    for line in path.read_text().splitlines():
        tag,*fields = line.split()
        assert tag in ("row","sel") and len(fields)==(11 if tag=="row" else 6)
        a = tuple(int(x) for x in fields)
        key = (tag,*a[:3])
        assert key not in store
        store[key] = a[3:]
    return store


def compare(t,u):
    expected = {(kind,p,n,j) for p,n in POINTS
                for kind,ids in (("sel",BUDGETS),("row",range(MAX_K+1))) for j in ids}
    if set(t)!=expected or set(u)!=expected:
        raise ValueError("missing or extra record")
    for key in t:
        if t[key]!=u[key]:
            raise ValueError((key,t[key],u[key]))


def verify(path):
    t = parse(path/"producer.txt")
    u = parse(path/"independent.txt")
    compare(t,u)
    print("matched",len(t),"records",len(POINTS)*(MAX_K+1),"rows",
          len(POINTS)*len(BUDGETS),"selections")
    p,n = 6,23898
    k = t["sel",p,n,360][2]
    assert k > 0
    key = ("row",p,n,k)
    datum = inputs(n)[k]
    # Subtract the missing multiplicity at the first omitted label
    # from the exact tail, then recompute the entire comparison.
    tail = sequence(Q(n,10000),N)
    x = Q(n,10000)
    z = Q((N+2)**2,(N+1)**2)*x/(2*(N+2))
    rem = (N+1)**2*tail[N][1]*z/(1-z)
    a = [sum((1 if i==k+1 else (i+1)**2)*tail[i][side]
             for i in range(k+1,N+1)) + side*rem for side in (0,1)]
    bad = (datum[0],canonical(*a,ceiling),*datum[2:])
    for fault,items,kw in (("dimension",bad,{}),("one-endpoint",datum,dict(endpoints=1)),
                            ("box-size",datum,dict(volume=48))):
        fake = (*items,*map(emit,costs(p,n,k,items,**kw)))
        try:
            compare({**t,key:fake},u)
        except ValueError:
            print("rejected",fault)
        else:
            raise AssertionError(fault)
    for p,n in POINTS:
        for d in BUDGETS:
            f,h,j = t["sel",p,n,d]
            cols = (p,n,d,f,h,j,dimension(j) if j>=0 else -1)
            if j>=0:
                prev = t["row",p,n,j-1][-1] if j>0 else -1
                print("choice",*cols,prev,t["row",p,n,j][-1])
            else:
                print("choice",*cols,-1,-1)
    def first(p,n,d=360):
        return t["sel",p,n,d][2]
    print("H1",all(0<=first(p,n)<r for (p,n),r in
                   zip(POINTS[:6],(19,21,22,25,28,35))))
    print("H2",5<first(6,23898)<=14 and
          (t["row",6,23898,5][-1]<0 or 360*t["row",6,23898,5][-1]>OUT))
    print("H3",0<=first(2,5450)<=5)
    print("H4",0<=first(6,23898)<=t["sel",6,23898,360][1]-2)
    print("H5",0<=first(128,80000,10**6)<=40)
    print("H6",all((row[-1]<=row[-2] if key[2]>0 else row[4:]==(0,0,0,0))
                   for key,row in t.items() if key[0]=="row"))


if __name__ == "__main__":
    assert __debug__
    if sys.argv[1]=="produce":
        produce()
    elif sys.argv[1]=="verify":
        verify(Path(sys.argv[2]))
    else:
        raise ValueError("expected produce or verify")
