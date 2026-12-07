"""Exact open hypercube projection and two independent free-field kernel evaluations."""
from itertools import combinations, product
from math import pi

import numpy as np
import sympy as sp


def open_cube():
    vertices=list(product(range(2),repeat=4))
    def up(v,i):
        return tuple(x+int(k==i) for k,x in enumerate(v))
    edges=[(v,i) for v in vertices for i in range(4) if v[i]==0]
    faces=[(v,i,j) for v in vertices for i,j in combinations(range(4),2) if v[i]==v[j]==0]
    curl=sp.zeros(len(faces),len(edges))
    for r,(v,i,j) in enumerate(faces):
        for edge,s in [((v,i),1),((up(v,i),j),1),((up(v,j),i),-1),((v,j),-1)]:
            curl[r,edges.index(edge)]=s
    # For each nonzero vertex, removing its last nonzero coordinate is a tree parent.
    tree=set()
    for v in vertices[1:]:
        i=max(k for k,x in enumerate(v) if x)
        base=tuple(x-int(k==i) for k,x in enumerate(v))
        tree.add((base,i))
    D=curl[:,[i for i,e in enumerate(edges) if e not in tree]]
    P=D*(D.T*D).inv()*D.T
    assert P==P.T==P*P and P*curl==curl
    boundary=sp.zeros(len(edges),len(vertices))
    for i,(v,k) in enumerate(edges):
        boundary[i,vertices.index(v)]=-1
        boundary[i,vertices.index(up(v,k))]=1
    assert curl*boundary==sp.zeros(len(faces),len(vertices))
    assert set(P.diagonal())=={sp.Rational(17,24)}
    origin=(0,0,0,0)
    for v in [origin,up(origin,2),up(up(origin,2),3)]:
        p=P[faces.index((origin,0,1)),faces.index((v,0,1))]
        print(f'unit 4-cube displacement {v}: P={p}, Wilson coefficient={3*p*p/2}, orbital coefficient={2*p*p/3}')
    print(f'unit 4-cube ranks: vertices {len(vertices)}, edges {len(edges)}, faces {len(faces)}, curl {P.trace()}')


def infinite_perpendicular(r,order):
    z,w=np.polynomial.legendre.leggauss(order)
    k=(z+1)*pi/2
    a=4*np.sin(k/2)**2
    w=w/2  # signed cube symmetries reduce normalized [-pi,pi] integral to average on [0,pi]
    a3=a[:,None,None]+a[None,:,None]+a[None,None,:]
    weight=w[:,None,None]*w[None,:,None]*w[None,None,:]
    omega=2*np.arcsinh(np.sqrt(a3)/2)
    return float((2/3)*np.sum(weight*np.sqrt(a3/(a3+4))*np.exp(-r*omega)))


def periodic_direct(n,r):
    k=2*pi*np.arange(n)/n
    h=4*np.sin(k/2)**2
    sums=[0.,0.]
    for x in h:
        a=x+h[:,None,None]+h[None,:,None]+h[None,None,:]
        a=np.where(a==0,np.inf,a)
        phase=np.cos(r*k)[None,:,None]
        sums[0]+=np.sum((x+h[:,None,None])/a*phase)
        sums[1]+=np.sum((x+h[None,:,None])/a*phase)
    # The omitted zero mode contributes only an O(n^-4) scalar term.
    return [v/n**4 for v in sums]


open_cube()
for r in [1,2,4,8,16,32,64]:
    x=infinite_perpendicular(r,50)
    y=infinite_perpendicular(r,80)
    assert abs(x-y)<3e-9/max(1,r)**2
    print(f'infinite axis r={r:2}: P={y:.12e}, pi^2 r^4 P={pi*pi*r**4*y:.9f}')
for n in [16,24,32]:
    f,g=periodic_direct(n,2)
    assert abs(f+g+1/n**4)<1e-14
    print(f'direct four-dimensional Fourier grid n={n}: P_perp={f:.10e}, P_parallel={g:.10e}')
assert abs(periodic_direct(32,2)[0]-infinite_perpendicular(2,80))<1e-6
