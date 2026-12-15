"""Real O(3) multiplets for the YM-R428c validation experiments."""
from functools import lru_cache
from math import factorial as fac, sqrt
import numpy as np
from scipy import linalg, sparse, special


def leg_tensor(beta,ell):
    # Exact in exact arithmetic for these degrees. Match the earlier real basis.
    z,w=np.polynomial.legendre.leggauss(10)
    theta=np.arccos(np.repeat(z,20))
    phi=np.tile(np.arange(20)*np.pi/10,10)
    legs=[]
    desc=[]
    coeff=[special.spherical_in(i,beta)/special.spherical_in(0,beta) for i in range(ell+1)]
    poly=np.polynomial.Legendre([(2*i+1)*a for i,a in enumerate(coeff)])
    ts=[-1.,1.]+[v.real for v in poly.deriv().roots() if abs(v.imag)<1e-12 and abs(v.real)<1]
    for j in range(ell+1):
        desc.append((j,(-1)**j))
        for m in range(-j,j+1):
            if hasattr(special,"sph_harm_y"):
                y=special.sph_harm_y(j,abs(m),theta,phi)
            else:
                y=special.sph_harm(abs(m),j,phi,theta)
            legs.append((y.imag if m<0 else y.real)*np.sqrt((8 if m else 4)*np.pi*coeff[j]))
    f=np.array(legs)
    pair=(f[:,None,:]*f[None,:,:]).reshape(len(legs)**2,-1)
    a=((pair*np.repeat(w/40,20))@pair.T).reshape((len(f),)*4)
    return np.ascontiguousarray(a),desc,min(poly(t) for t in ts)


@lru_cache(None)
def real_basis(j):
    # Complex coefficients (rows) of the real harmonics (columns), m=-j,...,+j.
    v=np.zeros((2*j+1,2*j+1),complex)
    v[j,j]=1
    for k in range(1,j+1):
        v[j+k,j+k]=1/sqrt(2)
        v[j-k,j+k]=(-1)**k/sqrt(2)
        v[j+k,j-k]=-1j/sqrt(2)
        v[j-k,j-k]=1j*(-1)**k/sqrt(2)
    return v


def cg(a,b,j,m,n):
    """Integer spins, Condon-Shortley phases. The total magnetic index is m+n."""
    t=m+n
    if abs(t)>j:
        return 0.
    lo=max(0,b-j-m,a+n-j)
    hi=min(a+b-j,a-m,b+n)
    f=(2*j+1)*fac(j+a-b)*fac(j-a+b)*fac(a+b-j)
    f*=fac(j+t)*fac(j-t)*fac(a-m)*fac(a+m)*fac(b-n)*fac(b+n)
    return sqrt(f/fac(a+b+j+1))*sum(
        (-1)**k/(fac(k)*fac(a+b-j-k)*fac(a-m-k)*fac(b+n-k)*fac(j-b+m+k)*fac(j-a-n+k))
        for k in range(lo,hi+1))


@lru_cache(None)
def coupling(a,b,j):
    z=np.zeros(((2*a+1)*(2*b+1),2*j+1),complex)
    for m in range(-a,a+1):
        for n in range(max(-b,-j-m),min(b,j-m)+1):
            z[(m+a)*(2*b+1)+n+b,j+m+n]=cg(a,b,j,m,n)
    z=np.kron(real_basis(a).conj().T,real_basis(b).conj().T)@z@real_basis(j)
    if (a+b-j)%2:
        z=z*(-1j)
    assert np.linalg.norm(z.imag)<1e-9
    mat=z.real.copy()
    assert np.linalg.norm(mat.T@mat-np.eye(2*j+1))<1e-9
    return mat


@lru_cache(None)
def rotation(j):
    """Rotation through a fixed angle about an axis with three nonzero components."""
    m=np.arange(-j,j+1)
    up=np.diag(np.sqrt((j-m[:-1])*(j+m[:-1]+1)),-1)
    g=.17*(up+up.T)+.23j*(up-up.T)+.41*np.diag(m)
    v=real_basis(j)
    r=v.conj().T@linalg.expm(-1j*g)@v
    assert np.linalg.norm(r.imag)<1e-10
    return r.real


def layout(desc):
    pos=0
    for j,sign in desc:
        yield j,sign,np.arange(pos,pos+2*j+1)
        pos+=2*j+1


def dim(desc):
    return sum(2*j+1 for j,_ in desc)


class Pair:
    """One M=0 column per multiplicity. Materialize all M only for retained modes."""
    def __init__(self,desc):
        self.desc=desc
        s=self.s=dim(desc)
        groups={}
        for a,x,left in layout(desc):
            for b,y,right in layout(desc):
                rows=(left[:,None]*s+right).ravel()
                for j in range(abs(a-b),a+b+1):
                    groups.setdefault((j,x*y),[]).append((rows,coupling(a,b,j)))
        self.groups=dict(sorted(groups.items()))
        self.cols={}
        idx=[]
        values=[]
        offsets=[0]
        for key,entries in self.groups.items():
            start=len(offsets)-1
            j,_=key
            for rows,cgmat in entries:
                w=cgmat[:,j]
                nz=np.flatnonzero(abs(w)>1e-14)
                idx.extend(rows[nz])
                values.extend(w[nz])
                offsets.append(len(idx))
            self.cols[key]=slice(start,len(offsets)-1)
        self.v0=sparse.csc_matrix((values,idx,offsets),shape=(s*s,len(offsets)-1))
        assert sum(len(entries)*(2*j+1) for (j,_),entries in self.groups.items())==s*s

    def reduce(self,m):
        # Scalar operators in each irrep. Process row tiles to cap the transient.
        z=self.v0
        norm2=0.
        diff=0.
        n=len(m)
        out=np.empty((n,z.shape[1]))
        for i in range(0,n,192):
            t=m[i:i+192]
            norm2+=np.vdot(t,t)
            r=t-m[:,i:i+192].T
            diff+=np.vdot(r,r)
            out[i:i+192]=z.T.dot(t.T).T
        b=z.T.dot(out)
        blocks={}
        for key,sl in self.cols.items():
            a=b[sl,sl]
            blocks[key]=(a+a.T)*.5
        red2=sum((2*j+1)*np.vdot(t,t) for (j,_),t in blocks.items())
        return blocks,sqrt(diff/norm2),abs(1-red2/norm2)

    def isometry(self,selected):
        outdesc=[key for key,_ in selected]
        u=np.zeros((self.s**2,dim(outdesc)))
        start=0
        for (key,coef) in selected:
            j,_=key
            sl=slice(start,start+2*j+1)
            for c,(rows,cgmat) in zip(coef,self.groups[key]):
                u[rows,sl]=c*cgmat
            start+=2*j+1
        s=self.s
        u=u.reshape(s,s,-1)
        return outdesc,u


def errors(desc,nxt,u):
    """Check invariance independently of the reduced spectrum."""
    s,o=dim(desc),dim(nxt)
    assert u.shape==(s,s,o)
    x=u.reshape(s*s,o)
    def parts(ds):
        return (linalg.block_diag(*(rotation(j) for j,p in ds)),
                np.concatenate([np.full(2*j+1,p) for j,p in ds]))
    a,p=parts(desc)
    b,q=parts(nxt)
    # (a tensor a) U = U b
    y=np.einsum("ia,jb,abk->ijk",a,a,u,optimize=True)
    return (np.linalg.norm(x.T@x-np.eye(o))/sqrt(o),
            np.linalg.norm(y-u@b)/sqrt(o),
            np.linalg.norm(np.kron(p,p)[:,None]*x-x*q)/sqrt(o))


def choose(K,G,depth,cap):
    items=[]
    required=[]
    for key,gram in G.items():
        a=K[key]
        f=a@gram@a if depth else gram
        e,q=np.linalg.eigh((f+f.T)/2)
        assert e[-1]>=-1e-10
        cost=2*key[0]+1
        for k in range(len(e)-1,-1,-1):
            opt=(key,q[:,k])
            if k==len(e)-1 and key in [(0,1),(1,-1)]:
                required.append(opt)
            else:
                items.append((cost,cost*max(e[k],0.),opt))
    assert len(required)==2
    left=cap-4
    dp=[(0.,0)]+[(-np.inf,0)]*left
    for index,(size,weight,_) in enumerate(items):
        bit=1<<index
        for t in range(left,size-1,-1):
            value,old=dp[t-size]
            if value+weight>dp[t][0]:
                dp[t]=value+weight,old|bit
    assert np.isfinite(dp[left][0])
    mask=dp[left][1]
    return required+[opt for k,(_,_,opt) in enumerate(items) if (mask>>k)&1]
