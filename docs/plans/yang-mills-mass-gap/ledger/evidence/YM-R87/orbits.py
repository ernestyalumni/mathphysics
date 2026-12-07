"""Gauge-orbit Wilson checks for the finite spectral calculation. Single BLAS thread."""
from collections import Counter
from itertools import combinations
from math import ceil, log
from pathlib import Path
import re
import numpy as np

def lattice(dims):
    lx,ly,lz = dims
    sites=lx*ly*lz
    def pos(x): return ((x[0]%lx)*ly+x[1]%ly)*lz+x[2]%lz
    neighbors=[]
    for i in range(sites):
        point=[i//(ly*lz),i//lz%ly,i%lz]
        row=[]
        for j in range(3):
            nxt=point.copy(); nxt[j]+=1; row.append(pos(nxt))
        neighbors.append(row)
    stars=[0]*sites
    faces=[]
    chords=[]
    parent=list(range(sites))
    def root(x):
        while parent[x]!=x: x=parent[x]
        return x
    for i,adj in enumerate(neighbors):
        for j,other in enumerate(adj):
            e=3*i+j
            stars[i]^=1<<e; stars[other]^=1<<e
            p,q=root(i),root(other)
            if p!=q: parent[q]=p
            else: chords.append(1<<e)
        for j,k in combinations(range(3),2):
            faces.append((1<<(3*i+j))^(1<<(3*adj[j]+k))^(1<<(3*adj[k]+j))^(1<<(3*i+k)))
    def span(basis):
        out=[0]
        for x in basis: out.extend([y^x for y in out])
        return out
    gauge=span(stars[1:])
    reps=span(chords)
    def energy(mask): return sum((mask & face).bit_count()%2 for face in faces)
    spatial=[energy(rep) for rep in reps]
    spin=Counter(sum(((conf>>i)^(conf>>j))&1 for i,adj in enumerate(neighbors) for j in adj)
                 for conf in range(1<<sites))
    return sites,reps,gauge,spatial,spin

def orbit_check(small,s):
    N,reps,gauge,mag,_=small
    n=3*N
    kernel=np.empty(1<<n)
    for mask in range(1<<n):
        kernel[mask]=sum(s**(n-(mask^h).bit_count()) for h in gauge)
    labels=np.array(reps)
    diag=np.sqrt(np.array([float(s**(n-k)) for k in mag]))
    eig=np.linalg.eigvalsh(kernel[labels[:,None]^labels[None,:]]*diag[:,None]*diag[None,:])
    return eig[-2]/eig[-1]

def one_slice(data,s):
    N,reps,_,spatial,spin=data
    n=3*N
    zm=sum(count*s**(n-k) for k,count in Counter(spatial).items())
    zt=sum(count*s**(n-k) for k,count in spin.items())
    assert len(reps)==1<<(2*N+1)
    return (1<<(n-1))*zm*zt

def main():
    base=Path(__file__).resolve().parent
    small,large=lattice((1,2,2)),lattice((2,2,2))
    for s in [2,3,4,5,8]:
        output=(base/("s%d.txt"%s)).read_text()
        raw=tuple(map(int,re.search(r"raw_one_slice_traces (\d+) (\d+)",output).groups()))
        assert raw==(one_slice(small,s),one_slice(large,s))
        bl,bu,cl=map(int,re.search(r"small_ratio_lower_x1e12=(\d+) odd_cut_ratio_upper_x1e12=(\d+) large_ratio_lower_x1e12=(\d+)",output).groups())
        cu=int(re.search(r"large_full_ratio_upper_x1e12=(\d+)",output).group(1))
        r=orbit_check(small,s)
        assert bl*1e-12-2e-12 < r < bu*1e-12+2e-12
        assert cl<=cu<bl<=bu
        factor=2*(2**17-1)
        cutoff=ceil(log(factor)/log(bl/cu))
        while bl**cutoff<=factor*cu**cutoff: cutoff+=1
        while bl**(cutoff-1)>factor*cu**(cutoff-1): cutoff-=1
        print(f"s={s} full traces match, direct small spectrum {r:.12f}, D_m<0 for m>={cutoff}")
if __name__ == "__main__":
    main()
