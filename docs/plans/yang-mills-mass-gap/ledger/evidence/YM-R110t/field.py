"""YM-R110t, Section 6: the holonomy a_0(Hol_3) around a small direction is, to first order at a flat connection of
class a, a free field with periodic momenta in directions 1 and 2, half-odd momentum in direction 4, and mass pi/l.
Deterministic check in double precision.  The quadratic form of 2 S_a at the flat connection is built from the actual
plaquettes (quaternions, numerical derivative), not from a formula in momentum space.
"""
import numpy as np, itertools, math, sys
def mul(a,b):
    a0,av=a[...,0],a[...,1:]; b0,bv=b[...,0],b[...,1:]
    return np.concatenate([(a0*b0-(av*bv).sum(-1))[...,None],a0[...,None]*bv+b0[...,None]*av+np.cross(av,bv)],-1)
def inv(a): return a*np.array([1,-1,-1,-1.])
def flat(L,s1=1,s2=1):
    U=np.zeros(tuple(L)+(4,4)); U[...,0]=1
    U[L[0]-1,:,:,:,0]=np.array([s1,0,0,0]); U[:,L[1]-1,:,:,1]=np.array([s2,0,0,0])
    U[:,:,L[2]-1,:,2]=np.array([0,1,0,0]);  U[:,:,:,L[3]-1,3]=np.array([0,0,1,0]); return U
def plaq(U,m,n):
    A=U[...,m,:]; B=np.roll(U[...,n,:],-1,axis=m); C=np.roll(U[...,m,:],-1,axis=n); D=U[...,n,:]
    return mul(mul(A,B),mul(inv(C),inv(D)))
def eps(L,m,n):
    e=np.ones(tuple(L))
    if (m,n)==(2,3): e[:,:,L[2]-1,L[3]-1]=-1
    return e
def left(y,U):   # sqrt(1-|y|^2)+y times U
    return mul(np.concatenate([np.sqrt(1-(y**2).sum(-1))[...,None],y],-1),U)
def lin(L,U0):
    """matrix of the vector parts of eps_p U_p, linear in y; also the linear part of a_0(Hol_3)"""
    N=int(np.prod(L))*12; rows=[]; h=1e-5; hol=[]
    for k in range(N):
        y=np.zeros(N); y[k]=h
        def f(y):
            U=left(y.reshape(tuple(L)+(4,3)),U0)
            P=np.concatenate([(eps(L,m,n)[...,None]*plaq(U,m,n))[...,1:].ravel() for m in range(4) for n in range(m+1,4)])
            H=U[:,:,0,:,2,:]
            for t in range(1,L[2]): H=mul(H,U[:,:,t,:,2,:])
            return P,H[...,0].ravel()
        a,b=f(y),f(-y); rows.append((a[0]-b[0])/(2*h)); hol.append((a[1]-b[1])/(2*h))
    return np.array(rows).T,np.array(hol).T
worst=0
for L,(s1,s2) in [((2,2,2,2),(1,1)),((3,2,2,2),(-1,1)),((2,3,3,2),(1,-1)),((2,2,2,3),(1,1))]:
    U0=flat(L,s1,s2)
    d,J=lin(L,U0); H=d.T@d                       # weight exp(-H/2) for the unit field
    w,V=np.linalg.eigh(H); zero=(w<1e-7)
    nzero=int(zero.sum()); assert nzero==3*int(np.prod(L))     # gauge directions only
    assert np.abs(J@V[:,zero]).max()<1e-6        # the holonomy is gauge invariant
    C=(J@V[:,~zero]/w[~zero])@(V[:,~zero].T@J.T)
    # prediction: <h(x)h(y)> = l_3 * sum_p e^{ip(x-y)}/(|X|/l_3 ... )/|v|^2, p_3=0, p_4 half-odd, covariance of the sum over x_3
    X=list(itertools.product(range(L[0]),range(L[1]),range(L[3]))); P=np.zeros((len(X),len(X)))
    for m1 in range(L[0]):
        for m2 in range(L[1]):
            for m4 in range(L[3]):
                p=np.array([2*np.pi*m1/L[0],2*np.pi*m2/L[1],2*np.pi*(m4+.5)/L[3]]); v2=(2-2*np.cos(p)).sum()
                ph=np.array([np.dot(p,x) for x in X]); P+=np.cos(ph[:,None]-ph[None,:])/v2*L[2]/(L[0]*L[1]*L[3])
    err=np.abs(C-P).max()/np.abs(P).max(); worst=max(worst,err); print(L,(s1,s2),"zero modes",nzero,"relative error %.1e"%err)
assert worst<1e-6; print("PASS")
