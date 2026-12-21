"""Small real symmetric pencils via cyclic Jacobi plane rotations."""
from math import copysign, hypot, sqrt

import numpy as np

TAU = 1e-10


def sym(m):
    return (m+m.T)/2


def eig(m):
    a = sym(np.array(m,dtype=float,copy=True))
    n = len(a)
    v = np.eye(n)
    norm = np.max(np.abs(a))
    for _ in range(80):
        rotated = False
        for p in range(n):
            for q in range(p+1,n):
                off = a[p,q]
                if abs(off)<=3e-17*norm or off==0:
                    continue
                gap = (a[q,q]-a[p,p])/(2*off)
                t = copysign(1,gap)/(abs(gap)+hypot(1,gap))
                c = 1/sqrt(1+t*t)
                s = c*t
                oldp, oldq = a[p,p], a[q,q]
                for k in range(n):
                    if k not in (p,q):
                        x,y = a[k,p],a[k,q]
                        a[k,p]=a[p,k]=c*x-s*y
                        a[k,q]=a[q,k]=s*x+c*y
                a[p,p],a[q,q]=oldp-t*off,oldq+t*off
                a[p,q]=a[q,p]=0
                x,y = v[:,p].copy(),v[:,q].copy()
                v[:,p],v[:,q] = c*x-s*y,s*x+c*y
                rotated = True
        if not rotated:
            order=np.argsort(a.diagonal())
            return a.diagonal()[order],v[:,order]
    raise ArithmeticError("cyclic Jacobi iteration failed to converge")


def metric(g):
    vals, vecs = eig(g)
    threshold = TAU*max(0.,vals[-1])
    if vals[0] < -threshold:
        raise ArithmeticError("substantial negative eigenvalue of covariance")
    keep = vals>threshold
    return vals, threshold, vecs[:,keep]


def whitening(g):
    vals, vecs = eig(g)
    if vals[0] <= max(0.,TAU*vals[-1]):
        return None,None
    transform = sym((vecs / np.sqrt(vals)) @ vecs.T)
    error = np.max(np.abs(transform@g@transform-np.eye(len(vals))))
    return (transform if error<=1e-6 else None), error


def spectra(mats, basis):
    names = ("L","U","G","D","M_delta")
    missing = {k:None for k in names}
    if not basis.shape[1]:
        return missing,None,None,False
    reduced = {k:sym(basis.T@m@basis) for k,m in mats.items()}
    whit, error = whitening(reduced["Gamma"])
    if whit is None:
        return missing,None,error,False
    reduced["M_delta"] = 0.10*reduced["L"]-reduced["G"]
    result = {k:eig(whit@reduced[k]@whit)[0] for k in names}
    lw,_ = whitening(reduced["L"])
    width = None if lw is None else eig(lw@reduced["G"]@lw)[0][-1]
    return result,width,error,True
