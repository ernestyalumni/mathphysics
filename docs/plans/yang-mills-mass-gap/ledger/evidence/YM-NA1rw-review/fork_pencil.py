"""Small real symmetric pencils via Householder tridiagonalization and shifted QR."""
from math import copysign, hypot

import numpy as np

TAU = 1e-10


def sym(m):
    return (m+m.T)/2


def eig(m):
    a = sym(np.array(m,dtype=float,copy=True))
    n = len(a)
    vectors = np.eye(n)
    scale = np.max(np.abs(a))
    if scale == 0:
        return np.zeros(n),vectors
    a /= scale
    for k in range(n-2):
        x = a[k+1:,k].copy()
        length = np.linalg.norm(x)
        if not length:
            continue
        x[0] += copysign(length,x[0])
        x /= np.linalg.norm(x)
        reflect = np.eye(len(x))-2*np.outer(x,x)
        a[k+1:,:] = reflect@a[k+1:,:]
        a[:,k+1:] = a[:,k+1:]@reflect
        vectors[:,k+1:] = vectors[:,k+1:]@reflect
        a = sym(a)
        a[k+2:,k] = a[k,k+2:] = 0.
    for size in range(n,1,-1):
        for _ in range(120):
            active = a[:size,:size]
            border = np.max(np.abs(active[:-1,-1]))
            if border <= 2e-16:
                active[:-1,-1] = active[-1,:-1] = 0.
                break
            # Wilkinson shift followed by an orthogonal similarity on the active block.
            delta = (active[-2,-2]-active[-1,-1])/2
            b = active[-2,-1]
            denom = abs(delta)+hypot(delta,b)
            shift = active[-1,-1] - (copysign(b*b/denom,delta) if denom else 0.)
            q,_ = np.linalg.qr(active-shift*np.eye(size))
            a[:size,:size] = sym(q.T@active@q)
            vectors[:,:size] = vectors[:,:size]@q
        else:
            raise ArithmeticError("shifted QR iteration failed to converge")
    order = np.argsort(a.diagonal())
    return scale*a.diagonal()[order],vectors[:,order]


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
