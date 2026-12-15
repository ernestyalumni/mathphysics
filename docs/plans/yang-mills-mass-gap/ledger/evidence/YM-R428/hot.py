"""YM-R428. HOTRG controls and finite-width scan using NumPy and SciPy."""
import sys
import numpy as np
from scipy.special import sph_harm_y, spherical_in

def site(b, ell):
    z, w = np.polynomial.legendre.leggauss(8)
    theta = np.arccos(np.repeat(z,16))
    phi = np.tile(np.arange(16)*np.pi/8,8)
    legs, inv = [], []
    for l in range(ell+1):
        for m in range(-l,l+1):
            y = sph_harm_y(l,abs(m),theta,phi)
            real = y.imag if m<0 else y.real
            legs.append(real*np.sqrt((8 if m else 4)*np.pi*spherical_in(l,b)))
            inv.append((-1)**l)
    f = np.array(legs)
    # Two copies of each spin variable share the integration node.
    r = (f[:,None,:]*f[None,:,:]).reshape(len(f)**2,-1)
    a = ((r*np.repeat(w/32,16))@r.T).reshape((len(f),)*4)
    p = np.array(inv)
    return a,p,p,0.

def sectors(m,p):
    return [np.linalg.eigvalsh(m[np.ix_(p==k,p==k)])[::-1] for k in (1,-1)]

def stack(state,cap,control=False):
    a,h,v,shift = state
    # M[(left1,left2),(right1,right2),top,bottom].
    H,V=len(h),len(v)
    pair=np.kron(h,h)
    t=np.tensordot(a,a,axes=([3],[2])).transpose(0,3,1,4,2,5)
    t=np.ascontiguousarray(t).reshape(H*H,H*H,V,V)
    r=t.reshape(H*H,-1)
    gram=r@r.T
    vals,vecs,labels=[],[],[]
    for sign in [1,-1]:
        mask=pair==sign
        s,u=np.linalg.eigh(gram[np.ix_(mask,mask)])
        embed=np.zeros((H*H,len(s)))
        embed[mask]=u
        vals.extend(s)
        vecs.append(embed)
        labels.extend([sign]*len(s))
    order=np.argsort(vals)[::-1]
    s=np.maximum(np.array(vals)[order],0.)
    k=min(cap,len(s))
    if not control:
        k=min(k,np.count_nonzero(s>1e-14*s[0]))
    while k and k<len(s) and s[k-1]>0 and s[k-1]-s[k]<=1e-8*s[k-1]:
        k-=1
    assert k
    u=np.concatenate(vecs,axis=1)[:,order[:k]]
    hp=np.array(labels)[order[:k]]
    left=(u.T@r).reshape(k,H*H,V,V)
    b=np.tensordot(left,u,axes=([1],[0])).transpose(0,3,1,2)
    norm=np.linalg.norm(b)
    return (b/norm,hp,v,2*shift+np.log(norm)),s[k:].sum()/s.sum()

def turn(state):
    a,h,v,c=state
    return a.transpose(2,3,0,1),v,h,c

def step(state,cap,control=False):
    horizontal,l1=stack(turn(state),cap,control)
    vertical,l2=stack(turn(horizontal),cap,control)
    return vertical,max(l1,l2)

def row(state):
    a,h,v,c=state
    m=np.tensordot(a,a,axes=([0,1],[1,0])).transpose(0,2,1,3)
    return m.reshape(len(v)**2,-1),np.kron(v,v),2*c

def stats(state):
    m,p,_=row(state)
    norm=np.linalg.norm(m)
    asym=np.linalg.norm(m-m.T)/norm
    leak=np.linalg.norm(m[p[:,None]!=p[None,:]])/norm
    even,odd=sectors((m+m.T)/2,p)
    return [even[0],*np.pad(odd,(0,3))[:3],asym,leak,
            min(np.r_[even,odd])/even[0],len(state[1]),len(state[2])]

def features(x,shift):
    s=np.linalg.eigvalsh((x+x.T)/2)[::-1]
    logs=[np.log(sum(s**j))+j*shift for j in [1,2,4]]
    return np.array(logs+[np.exp(logs[2]-2*logs[1]),np.log(s[0]/s[1])/2])

def controls():
    a=site(1.2,1)
    m,_,_=row(a)
    squared=m@m
    timed,_=stack(a,16,True)
    t,_,c=row(timed)
    ev=lambda x: np.linalg.eigvalsh((x+x.T)/2)[::-1]
    r,s=ev(squared),ev(t)
    err=max(abs(r/r[0]-s/s[0]))
    bad=abs(np.log(s[0]/s[1])-np.log(ev(m)[0]/ev(m)[1]))
    print("time",err,"stride mutant",bad)
    assert err<1e-10 and bad>1e-3
    f=a[0]
    full=np.einsum("abij,bckl,cdmn,daop->ikmojlnp",f,f,f,f,
                   optimize=True).reshape(256,256)
    direct=features(full@full,0.)
    print("full",*direct)
    for cap in [9,16]:
        blocked,loss=step(a,cap,True)
        mt,_,shift=row(blocked)
        val=features(mt,shift)
        print("cap",cap,"loss",loss,"measured",*val,"diff",*(val-direct))
        if cap==16:
            assert max(abs(val-direct))<1e-8

if __name__=="__main__":
    if sys.argv[1]=="control":
        controls()
    elif sys.argv[1]=="scan":
        print("beta,ell,D,L,e,o,o2,o3,asym,leak,min_eig,h,v,loss")
        for b in [.1,.6,1.2,1.4,1.6,2.]:
            for ell in [2,3]:
                for cap in [9,16]:
                    a=site(b,ell)
                    loss=0.
                    for L in [2,4,8,16,32,64]:
                        if L>2:
                            a,loss=step(a,cap)
                        print(b,ell,cap,L,*stats(a),loss,sep=",",flush=True)

