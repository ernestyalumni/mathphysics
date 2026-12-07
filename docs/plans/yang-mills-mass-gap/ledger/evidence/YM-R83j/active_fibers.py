"""Exact positive activation and direct center-fiber sums on a two-site Wilson torus."""
from fractions import Fraction as F
from functools import reduce
from itertools import combinations,product
from math import prod
from operator import xor

def mul(a,b):
    r,x,y,z=a;s,u,v,w=b
    vals=(r*s-x*u-y*v-z*w,r*u+x*s+y*w-z*v,r*v-x*w+y*s+z*u,r*w+x*v-y*u+z*s)
    assert all(v%2==0 for v in vals)
    return tuple(t//2 for t in vals)
def inv(a):return (a[0],-a[1],-a[2],-a[3])
def make(seed):
    sites=list(product(range(2),range(1),range(1),range(1)))
    edges=[(x,i) for x in sites for i in range(4)]
    index={e:i for i,e in enumerate(edges)}
    axes=[tuple(2*s*(i==j) for i in range(4)) for j in range(4) for s in (-1,1)]
    group=axes+list(product((-1,1),repeat=4))
    links={}
    for edge in edges:
        seed=(1103515245*seed+12345)%(2**31)
        links[edge]=group[(seed>>12)%24]
    def adv(x,i):return (1-x[0],0,0,0) if i==0 else x
    plaquettes=[]
    for x in sites:
        for i,j in combinations(range(4),2):
            es=((x,i),(adv(x,i),j),(adv(x,j),i),(x,j))
            word=mul(mul(links[es[0]],links[es[1]]),mul(inv(links[es[2]]),inv(links[es[3]])))
            bd=reduce(xor,(1<<index[e] for e in es))
            # Canonical seams at the last coordinate of the direction pair.
            seam=(x[0]==1) if i==0 else True
            plaquettes.append((bd,word[0],(i,j),seam))
    return plaquettes,len(edges)

def check(seed,q,neg0,neg1,toggle=None):
    rows,E=make(seed);nf=len(rows)
    all_curv={sum((((z&bd).bit_count()%2)<<k) for k,(bd,*_) in enumerate(rows)) for z in range(1<<E)}
    masks=[sum(1<<k for k,(bd,h,ij,seam) in enumerate(rows) if ij in neg and seam) for neg in (neg0,neg1)]
    if toggle is not None:
        masks[1]=masks[0]^(1<<toggle)
    delta=masks[0]^masks[1]
    good=[any(not ((delta^v)&P) for v in all_curv) for P in range(1<<nf)]
    common=[];parts=[]
    for B in masks:
        zsum=F(0);joint=F(0);bad=F(0)
        for curv in all_curv:
            signed=[h*(-1)**(((curv^B)>>k)&1) for k,(bd,h,*_) in enumerate(rows)]
            weight=q**sum(signed)
            zsum+=weight
            # Sum independent active/inactive Bernoullis under this sign field.
            d={0:F(1)}
            for k,b in enumerate(signed):
                if b<=0:continue
                off=q**(-2*b)
                d={**{P:t*off for P,t in d.items()},**{P|(1<<k):t*(1-off) for P,t in d.items()}}
            assert sum(d.values())==1
            joint+=weight*sum(t for P,t in d.items() if good[P])
            bad+=weight*sum(t for P,t in d.items() if not good[P])
        assert zsum==joint+bad
        parts.append(zsum);common.append(joint)
    assert common[0]==common[1] and 0<common[0]<=min(parts)
    probabilities=[v/z for v,z in zip(common,parts)]
    assert probabilities[0]/probabilities[1]==parts[1]/parts[0]
    print('seed',seed,'q',q,'absolute double-traces',[abs(x[1]) for x in rows],
          'center syndromes',len(all_curv),'Z1/Z0',parts[1]/parts[0],'P0(G)',probabilities[0],'P1(G)',probabilities[1])
    if toggle is not None:
        assert min(probabilities)>=q**(-4)
    return probabilities
if __name__=='__main__':
    cases=[(17,F(2),set(),{(0,1)}),(35,F(3,2),{(2,3)},{(2,3),(0,1)}),(77,F(2),set(),{(1,2),(0,3)}),
           (106,F(3,2),{(0,2),(1,3)},{(0,1),(2,3)})]
    events=[check(*case) for case in cases]
    assert any(0<x<1 and 0<y<1 and x!=y for x,y in events)
    check(106,F(3,2),{(0,2),(1,3)},set(),toggle=1)
