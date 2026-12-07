"""Enumerate finite transverse chains and check the compact-band normalization."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import product,combinations
from math import comb,prod

def transverse(l,k,f):
    def point(x,y,z): return x+l*(y+k*z)
    def edge(x,y,z,dr):
        v=point(x,y,z)
        w=point((x+(dr==0))%l,(y+(dr==1))%k,z)
        return (1<<v)^(1<<w)
    # Independent membership test via GF(2) boundary at the vertices.
    A=defaultdict(list);B=defaultdict(list)
    for x in product(range(k*f), repeat=l):
        edges=[edge(i,a%k,a//k,0) for i,a in enumerate(x)]
        boundary=0
        for e in edges:boundary^=e
        A[boundary].append(edges)
    for y in product(range(l*f),repeat=k):
        edges=[edge(a%l,j,a//l,1) for j,a in enumerate(y)]
        boundary=0
        for e in edges:boundary^=e
        B[boundary].append(edges)
    counts=Counter()
    for bd,vv in A.items():
        for x in vv:
            for y in B.get(bd,()):
                edges=x+y;degree=Counter()
                for e in edges:
                    while e:
                        bit=e&-e;degree[bit]+=1;e-=bit
                cross=sum(v==4 for v in degree.values())
                assert cross in (0,1) and all(v in (2,4) for v in degree.values())
                if cross:counts['bouquet']+=1
                else:
                    reachable=next(iter(degree))
                    for _ in range(l+k):
                        for e in edges:
                            if reachable&e:reachable|=e
                    counts['simple' if reachable.bit_count()==len(degree) else 'separate']+=1
    d=l+k
    assert counts['simple']==2*f*l*k*(comb(d,l)-d)//d
    assert counts['bouquet']==f*l*k and counts['separate']==f*(f-1)*l*k
    connected=counts['simple']+counts['bouquet']
    print('transverse',l,k,f,'simple',counts['simple'],'bouquet',counts['bouquet'],'separate',counts['separate'],'connected multiplicity',connected)

def finite_group():
    axes=[tuple(2*s*(i==j) for i in range(4)) for j in range(4) for s in (-1,1)]
    group=axes+list(product((-1,1),repeat=4))
    pos={x:i for i,x in enumerate(group)}
    def mul(a,b):
        r,x,y,z=a;s,u,v,w=b
        out=(r*s-x*u-y*v-z*w,r*u+x*s+y*w-z*v,r*v-x*w+y*s+z*u,r*w+x*v-y*u+z*s)
        assert all(c%2==0 for c in out)
        return pos[tuple(c//2 for c in out)]
    M=[[mul(a,b) for b in group]for a in group]
    inv=[pos[(r,-x,-y,-z)] for r,x,y,z in group]
    ch=[a[0] for a in group]
    assert sum(t*t for t in ch)==24 and sum(t**4 for t in ch)==48
    def val(x,y):return ch[M[x][inv[y]]]
    for n in (1,2,3):
        for g,h in ((1,1),(1,8),(8,8),(2,3),(8,15),(0,23)):
            total=0
            for seq in product(range(24),repeat=n):
                inner=prod(val(seq[j],seq[j+1]) for j in range(n-1))
                seam=ch[M[M[M[seq[-1]][h]][inv[seq[0]]]][inv[g]]]
                total+=inner*seam
            weight=F(total,48**n)
            assert weight==F(ch[g]*ch[h],4**n)
    print('binary tetrahedral group size',len(group),'band checks',18,'single/double winding-character moments',1,2)

def rank_check(L):
    pts=list(product(range(L),repeat=4));pos={x:i for i,x in enumerate(pts)}
    def step(x,i):
        z=list(x);z[i]=(z[i]+1)%L;return tuple(z)
    def link(x,i):return 1<<(4*pos[x]+i)
    def bd(x,ij):
        i,j=ij
        return link(x,i)^link(step(x,i),j)^link(step(x,j),i)^link(x,j)
    basis={}
    def reduce(x):
        while x and x.bit_length() in basis:x^=basis[x.bit_length()]
        return x
    for i,j in ((0,1),(2,3)):
        for x in pts:
            v=reduce(bd(x,(i,j)))
            if v:basis[v.bit_length()]=v
    checks=0
    for i,j in ((0,2),(0,3),(1,2),(1,3)):
        fibers=defaultdict(list)
        for x in pts:fibers[x[i],x[j]].append(bd(x,(i,j)))
        for fiber in fibers.values():
            for a,b in combinations(fiber,2):
                assert reduce(a^b)!=0
                checks+=1
    print('L',L,'GF(2) rank of 12/34 plaquette boundary span',len(basis),'excluded two-mixed-face closures',checks)

if __name__=='__main__':
    for case in ((3,3,1),(3,3,2),(3,4,1),(4,4,1)):transverse(*case)
    finite_group()
    for side in (3,4):rank_check(side)
