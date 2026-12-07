"""Check every canonical axial-tree strip and its non-Abelian holonomy inequality."""
from collections import Counter
from itertools import product
from math import acos, cos, sin
from random import Random

import numpy as np


def step(v,j): return tuple(x+int(i==j) for i,x in enumerate(v))


def walk(word):
    v=(0,)*4
    pairs=[]
    for axis in word:
        pairs.append((v,axis))
        v=step(v,axis)
    return pairs


def canonical(v): return [j for j,n in enumerate(v) for _ in range(n)]


def mul(q,p):
    a,b,c,d=q
    x,y,z,w=p
    return np.array((a*x-b*y-c*z-d*w,a*y+b*x+c*w-d*z,a*z-b*w+c*x+d*y,a*w+b*z-c*y+d*x))


def inv(q): return q*np.array((1,-1,-1,-1))


def run(L):
    rng=Random(347+L)
    links={}
    for v in product(range(L+1),repeat=4):
        for j in range(4):
            if v[j]<L:
                n=np.array([rng.gauss(0,1) for _ in range(3)])
                n/=np.linalg.norm(n)
                t=.08*rng.random()
                links[(v,j)]=np.r_[cos(t),sin(t)*n]
    one=np.array([1.,0.,0.,0.])
    def val(path):
        q=one
        for e in path: q=mul(q,links[e])
        return q
    def angle(q): return acos(np.clip(q[0],-1,1))
    worst=0
    longest=0
    for v,j in links:
        ws=canonical(v)+[j]
        original=walk(ws)
        straight=walk(canonical(step(v,j)))
        k=len(ws)-1
        faces=set()
        chain=Counter()
        total=0.
        while k and ws[k-1]>j:
            axis=ws[k-1]
            base=walk(ws)[k-1][0]
            face=(base,axis,j)
            assert face not in faces
            faces.add(face)
            upper=[(base,axis),(step(base,axis),j)]
            lower=[(base,j),(step(base,j),axis)]
            chain.update(upper)
            chain.subtract(lower)
            total+=angle(mul(val(upper),inv(val(lower))))
            ws[k-1],ws[k]=ws[k],ws[k-1]
            k-=1
        assert walk(ws)==straight
        difference=Counter(original); difference.subtract(straight)
        assert all(chain[e]==difference[e] for e in set(chain)|set(difference))
        chord=angle(mul(val(original),inv(val(straight))))
        assert chord<=total+2e-7
        if total: worst=max(worst,chord/total)
        longest=max(longest,len(faces))
    assert longest==3*L
    print(f'L={L}: {len(links)} edges, distinct strips at every edge, longest {longest}, '
          f'largest nonempty holonomy angle/sum of face angles {worst:.9f}')


for L in [1,2,3,4]: run(L)
