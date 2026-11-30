"""Exact-law rejection design for elementary Wilson forces on a 2-by-4 sheet."""
import argparse
import json
import math
import time
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

import numpy as np

base=Path(__file__).resolve().parent
layer=run_path(str(base/"sheet_pilot.py"))
endpoint=layer["endpoint"]
N=8192


def haar(rng,shape):
    q=rng.normal(size=(*shape,4))
    return q/np.linalg.norm(q,axis=-1,keepdims=True)


def mul(x,y):
    v=x[...,:1]*y[...,1:]+y[...,:1]*x[...,1:]+np.cross(x[...,1:],y[...,1:])
    return np.concatenate((x[...,:1]*y[...,:1]-(x[...,1:]*y[...,1:]).sum(axis=-1,keepdims=True),v),axis=-1)


def inverse(x):
    return x*np.array([1,-1,-1,-1])


def conjugate_links(h,x):
    return mul(mul(h,x),inverse(h[:,::-1,:]))


def sphere(r):
    # B(r)=2I1(r)/r and B'(r)/(r B(r)), both finite at zero.
    v=r*r/4
    term=np.ones_like(r)
    total=term.copy()
    dt=term/2
    dsum=dt.copy()
    for j in range(1,37):
        term=term*v/(j*(j+1))
        dt=dt*v/(j*(j+2))
        total+=term
        dsum+=dt
    return total,dsum/(2*total)


def characters(x):
    c=np.empty((len(x),endpoint["DIM"]))
    c[:,0],c[:,1]=1,2*x
    for j in range(2,c.shape[1]):
        c[:,j]=2*x*c[:,j-1]-c[:,j-2]
    return c


def endpoints(rng,four):
    samples=np.empty((N,2))
    left=np.arange(N)
    while left.size:
        q=haar(rng,(len(left),2))[:,:,0]
        k=((characters(q[:,0])*four)*characters(q[:,1])).sum(axis=1)
        ok=4*rng.random(len(left))<k*k
        samples[left[ok]]=q[ok]
        left=left[~ok]
    return samples


def links(t):
    a=np.zeros((N,2,4))
    a[:,0,0]=1
    a[:,1,0]=t
    a[:,1,1]=np.sqrt(1-t*t)
    return a


def draw(rng,B,L,R,fx,fy,stats):
    kmax=B*(np.linalg.norm(L,axis=2)+np.linalg.norm(R,axis=2))
    envelope=sphere(kmax)[0].prod(axis=1)
    h=np.empty((N,2,4))
    left=np.arange(N)
    while left.size:
        stats["temporal_proposals"]+=len(left)
        if stats["temporal_proposals"]>60000000:
            raise RuntimeError("registered temporal proposal ceiling")
        cand=haar(rng,(len(left),2))
        force=B*(L[left]+conjugate_links(cand,R[left]))
        bound=sphere(np.linalg.norm(force,axis=2))[0].prod(axis=1)/envelope[left]
        assert max(bound)<1+1e-12
        ok=rng.random(len(left))<bound
        h[left[ok]]=cand[ok]
        left=left[~ok]
    v=B*(L+conjugate_links(h,R))
    radius=np.linalg.norm(v,axis=2)
    z=np.empty_like(v).reshape(-1,4)
    vec=v.reshape(-1,4)
    ix=np.arange(2*N)
    while ix.size:
        stats["spatial_proposals"]+=len(ix)
        cand=haar(rng,(len(ix),))
        prob=np.exp((cand*vec[ix]).sum(axis=1)-radius.ravel()[ix])
        ok=rng.random(len(ix))<prob
        z[ix[ok]]=cand[ok]
        ix=ix[~ok]
    z=z.reshape(N,2,4)
    X=B*fx
    Y=B*conjugate_links(h,fy)
    a=(X*z).sum(axis=(1,2))
    b=(Y*z).sum(axis=(1,2))
    _,trans=sphere(radius)
    longitudinal=1-3*trans-(radius*trans)**2
    assert min(longitudinal.ravel())>0
    mean=trans[:,:,None]*v
    mx=(X*mean).sum(axis=(1,2))
    my=(Y*mean).sum(axis=(1,2))
    axis=np.divide(v,radius[:,:,None],out=np.zeros_like(v),where=radius[:,:,None]>0)
    cov=(trans*(X*Y).sum(axis=2)+(longitudinal-trans)*(X*axis).sum(axis=2)*(Y*axis).sum(axis=2)).sum(axis=1)
    return a,b,mx,my,cov


def run(beta,seed,output):
    start=time.monotonic()
    rng=np.random.Generator(np.random.PCG64(seed))
    four=np.array(endpoint["coefficients"](beta)[0])
    z=np.array([0.,.3,2.,7.9])
    b,c=sphere(z)
    assert b[0]==1 and c[0]==.25
    for x,value,trans in zip(z[1:],b[1:],c[1:]):
        # Independent positive Bessel series at the three nonzero stress points.
        i1=sum((x/2)**(2*k+1)/(math.factorial(k)*math.factorial(k+1)) for k in range(37))
        i2=sum((x/2)**(2*k+2)/(math.factorial(k)*math.factorial(k+2)) for k in range(37))
        assert abs(value-2*i1/x)<1e-12 and abs(trans-i2/(x*i1))<1e-14
    p,q=endpoints(rng,four),endpoints(rng,four)
    def K(x,y):
        return ((characters(x)*four)*characters(y)).sum(axis=1)
    x,y,u,v=p[:,0],p[:,1],q[:,0],q[:,1]
    log_obs=.5*np.log(K(x,y)*K(u,v)/(K(x,v)*K(u,y)))
    x,y,u,v=[links(i) for i in (x,y,u,v)]
    fx,fy=u-x,v-y
    s,t=rng.random((2,N,1,1))
    L,R=x+s*fx,y+t*fy
    stats={"temporal_proposals":0,"spatial_proposals":0}
    one=draw(rng,float(beta),L,R,fx,fy,stats)
    two=draw(rng,float(beta),L,R,fx,fy,stats)
    raw=(one[0]-two[0])*(one[1]-two[1])/4
    conditional=((one[2]-two[2])*(one[3]-two[3])+one[4]+two[4])/4
    group=np.array([log_obs,raw,conditional]).reshape(3,64,128).mean(axis=2)
    ref=layer["reference"](96,four)
    results={}
    for name,values in zip(("outer_log","microscopic","conditioned"),group):
        mean,se=values.mean(),values.std(ddof=1)/8
        d=values-group[0]
        results[name]=dict(mean=float(mean),se=float(se),diff=float(d.mean()),
            paired_se=float(d.std(ddof=1)/8),precision=bool(se<=1/240),within_three=bool(abs(mean-ref)<=3*se))
    result=dict(beta=str(beta),seed=seed,draws=N,reference=ref,estimates=results,
                seconds=time.monotonic()-start,**stats)
    with (output/f"microscopic-{seed}.json").open("x") as f:
        json.dump(result,f,indent=2)
    with (output/f"microscopic-{seed}-groups.tsv").open("x") as f:
        np.savetxt(f,group.T,fmt="%.17g",delimiter="\t",header="outer_log\tmicroscopic\tconditioned",comments="")
    print(json.dumps(result),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    for beta,seed in ((Q(12,5),2812401),(Q(4),2814001)):
        run(beta,seed,args.output)
