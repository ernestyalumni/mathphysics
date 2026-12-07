"""Finite projection, random color-frame source norms and cubic Hessian eigenvalues."""
from fractions import Fraction as F
from itertools import combinations, product

import numpy as np


def exterior_matrix(z):
    B=np.zeros((6,4),dtype=z.dtype)
    for row,(i,j) in enumerate(combinations(range(4),2)):
        B[row,j]=z[i]
        B[row,i]=-z[j]
    return B


def controls():
    rng=np.random.default_rng(413)
    sites=list(product(range(2),repeat=4)); W=len(sites)
    P=np.zeros((6*W,6*W))
    for k in sites:
        if not any(k): continue
        z=np.array(k,dtype=float)
        D=exterior_matrix(z)
        face=D@D.T/(z@z)
        phases=np.array([(-1)**sum(a*b for a,b in zip(k,r)) for r in sites])
        P+=np.kron(np.outer(phases,phases)/W,face)
    s=np.array([.5,-.5,.5,.5]); n=np.array([.36,.48,.8])
    D=exterior_matrix(s)
    ran=np.kron(P,np.eye(3))+np.kron(np.ones((W,W))/W,np.kron(D@D.T,np.eye(3)-np.outer(n,n)))
    np.testing.assert_allclose(ran,ran@ran,atol=1e-13)
    assert round(np.trace(ran))==9*W-3
    comp=np.eye(18*W)-ran
    for _ in range(10):
        x=rng.normal(size=18*W)
        np.testing.assert_allclose(x@comp@x,np.linalg.norm(comp@x)**2,atol=1e-12)
    R=P[:6,:6]
    eigen=np.linalg.eigvalsh((1-1/(3*W))*np.eye(6)-R)
    print('2^4 conditional Gaussian ranks',round(np.trace(ran)),round(np.trace(comp)),
          'and averaged Hessian eigenvalues',eigen.round(12))
    assert abs(eigen[0]-1/3)<1e-13 and abs(eigen[-1]-11/16)<1e-13


def discrete(L,h):
    tt=sum(F(v[0]*v[1],4*sum(v)) for v in product(h,repeat=4) if sum(v))/L**4
    a=F(1,2)+F(1,6*L**4)
    assert F(1,16)<=tt<=F(1,8)
    print(f'L={L}: mixed entry {tt}, curvature eigenvalues {a-2*tt} and {a+2*tt}')


def infinite(order):
    z,w=np.polynomial.legendre.leggauss(order)
    k=(z+1)*np.pi/2; w=w/2; h=4*np.sin(k/2)**2
    a=h[:,None,None]+h[None,:,None]+h[None,None,:]
    ww=w[:,None,None]*w[None,:,None]*w[None,None,:]
    return float(.25*np.sum(ww*h[:,None,None]*h[None,:,None]/np.sqrt(a*(a+4))))


controls()
for L,hs in [(2,[0,4]),(3,[0,3,3]),(4,[0,2,4,2])]: discrete(L,hs)
t=infinite(64)
assert abs(t-infinite(43))<5e-13
print(f'ordered cubic-volume limit t={t:.12f}, Hessian eigenvalues {0.5-2*t:.12f}, {0.5+2*t:.12f}')
