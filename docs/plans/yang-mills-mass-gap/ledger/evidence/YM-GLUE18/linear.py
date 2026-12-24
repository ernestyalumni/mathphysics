# YM-GLUE18, check: weak-coupling limit of `layer` with all links 1. (curl^T curl + 2) d = 0 in the cube, d = 1 on one boundary link.
# Scalar on links (each color component separately). Influence per core link = sum over boundary links b of sum over core links |d|, divided by the number of core links.
import sys, numpy as np
n=int(sys.argv[1])
inside=lambda x,m: all(0<=x[j]<n-(j==m) for j in range(3))
links=[((i,j,k),m) for i in range(n) for j in range(n) for k in range(n) for m in range(3) if inside((i,j,k),m)]
e=lambda x,m,s=1: tuple(x[j]+s*(j==m) for j in range(3))
pl=set()
for x,m in links:
    for k in range(3):
        if k!=m:
            for y in (x,e(x,k,-1)): pl.add((y,min(m,k),max(m,k)))
idx={l:i for i,l in enumerate(links)}; bd={}
rows=[]
for y,m,k in pl:
    r=[]
    for l,s in (((y,m),1),((e(y,m),k),1),((e(y,k),m),-1),((y,k),-1)):
        if l not in idx: bd.setdefault(l,len(bd))
        r.append((l,s))
    rows.append(r)
A=2*np.eye(len(links)); B=np.zeros((len(links),len(bd)))
for r in rows:
    for l,s in r:
        if l in idx:
            for q,t in r:
                if q in idx: A[idx[l],idx[q]]+=s*t
                else: B[idx[l],bd[q]]+=s*t
X=np.abs(np.linalg.solve(A,-B)); dep=np.array([1+min(min(x[j],n-1-x[j]-(j==m)) for j in range(3)) for x,m in links])
print("linear side",n,"links",len(links),"boundary links",len(bd),"influence:"," ".join(f"{X[dep>=c].sum()/(dep>=c).sum():.4f}" for c in range(1,dep.max()+1)))
