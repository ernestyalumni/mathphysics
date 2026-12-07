"""Exact full-graph SU(2) Wilson moments via contractions of spherical tensors."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,permutations,product
from math import comb,factorial,prod
import sys
from finite_results import expo,show

EDGES=tuple(combinations(range(4),2))
PERMS=[tuple(EDGES.index(tuple(sorted((p[i],p[j])))) for i,j in EDGES) for p in permutations(range(4))]
MASKS=[(1,)*6,(1,1,-1,1,1,1),(1,1,-1,1,-1,1),(1,1,-1,1,-1,-1),(-1,1,1,1,1,-1)]
def canonical(k):
    return min(tuple(k[j] for j in p) for p in PERMS)

@lru_cache(None)
def match(exps):
    """Contraction weights for repeat copies of 1, 2 or 3 external vectors."""
    n=sum(exps)
    if n%2: return []
    denom=prod(range(1,n+2,2))
    pref=F(prod(factorial(i) for i in exps),denom)
    pairs=tuple(combinations(range(len(exps)),2))
    out=[]
    for off in product(*(range(1+min(exps[i],exps[j])) for i,j in pairs)):
        rest=list(exps)
        for v,(i,j) in zip(off,pairs):
            rest[i]-=v;rest[j]-=v
        if any(v<0 or v%2 for v in rest): continue
        loops=[v//2 for v in rest]
        den=prod(2**v*factorial(v) for v in loops)*prod(factorial(v) for v in off)
        out.append((off,pref/den))
    return out

@lru_cache(None)
def triangle(a,b,c):
    return sum((w/F(a+k+1) for (k,),w in match((b,c)) if (a+k)%2==0),F(0))

@lru_cache(None)
def dots(l):
    a,b,c,d,e,f=(2*x for x in l)
    return sum(w*triangle(a+x,b+y,d+z) for (x,y,z),w in match((c,e,f)))

@lru_cache(None)
def radial(d):
    # E rho^d=(3/2)_d/(2)_d, rho=|Im U|^2.
    return prod((F(3+2*j,4+2*j) for j in range(d)),start=F(1))

@lru_cache(None)
def crosses(k):
    deg=[0]*4
    for (i,j),v in zip(EDGES,k):
        deg[i]+=v;deg[j]+=v
    integ=F(0)
    for l in product(*(range(v+1) for v in k)):
        coeff=prod(comb(n,m) for n,m in zip(k,l))
        integ+=(-1)**sum(l)*coeff*dots(l)
    return integ*prod(radial(d) for d in deg)

def weak_comps(n,k):
    if k==1:
        yield (n,);return
    for q in range(n+1):
        for t in weak_comps(n-q,k-1): yield (q,)+t

def inputs(n):
    """Group multinomial terms by graph symmetry before expensive integrals."""
    cache={}
    for k in weak_comps(n,6):
        key=canonical(k)
        row=cache.setdefault(key,[0]*5)
        multi=factorial(n)//prod(factorial(v) for v in k)
        for s,mask in enumerate(MASKS):
            neg=sum(v for v,sign in zip(k,mask) if sign<0)%2
            row[s]+=(-1 if neg else 1)*multi
    return [sum(row[s]*crosses(k) for k,row in cache.items()) for s in range(5)]

def run(degree):
    b=F(1,4)
    ex=expo(-6*b)
    accum=[F(0)]*5; past=[]
    for n in range(degree+1):
        past.append(inputs(n))
        for s,mask in enumerate(MASKS):
            base=sum(mask)
            v=sum(comb(n,j)*base**(n-j)*(-2)**j*past[j][s] for j in range(n+1))
            accum[s]+=b**n*v/factorial(n)
        print('moment order',n,'completed',flush=True)
    rem=(6*b)**(degree+1)/factorial(degree+1)
    for s in range(5):
        assert accum[s]>0
        print('beta 1/4 order',degree,'s',s,'exact-moment enclosure',show((ex[0]*accum[s]-rem,ex[1]*accum[s]+rem),12))

if __name__=='__main__':
    assert dots((1,0,0,0,0,0))==F(1,3)
    assert crosses((1,0,0,0,0,0))==F(3,8)
    assert crosses((1,1,0,0,0,0))==F(5,32)
    run(int(sys.argv[1]))
