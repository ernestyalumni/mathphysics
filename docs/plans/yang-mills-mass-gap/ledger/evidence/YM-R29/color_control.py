"""Four-dimensional SU(2) staple, conditional color observer, and Haar variance controls."""
import argparse
import itertools
import json
import math
from pathlib import Path
from runpy import run_path

import numpy as np
from numpy.polynomial.legendre import leggauss

micro=run_path(str(Path(__file__).resolve().parents[1]/"YM-R28"/"microscopic_pilot.py"))
haar,mul,inv,sphere=[micro[k] for k in ("haar","mul","inverse","sphere")]


def geometry(L):
    sites=list(itertools.product(range(L),repeat=3))
    index={x:i for i,x in enumerate(sites)}
    edges=[(x,m) for x in sites for m in range(3)]
    def step(x,m):
        return tuple((v+(i==m))%L for i,v in enumerate(x))
    def e(x,m):
        return 3*index[x]+m
    source=np.array([index[x] for x,m in edges])
    target=np.array([index[step(x,m)] for x,m in edges])
    colors=np.array([2*m+sum(x[j] for j in range(3) if j!=m)%2 for x,m in edges])
    P=np.array([[e(x,m),e(step(x,m),n),e(step(x,n),m),e(x,n)]
                for x in sites for m,n in itertools.combinations(range(3),2)])
    assert all(len(set(colors[p]))==4 and len(set(p))==4 for p in P)
    return source,target,colors,P


def move(h,field,src,dst):
    return mul(mul(h[...,src,:],field),inv(h[...,dst,:]))


def magnetic(z,P):
    sides=z[P]
    return mul(mul(sides[:,0],sides[:,1]),mul(inv(sides[:,2]),inv(sides[:,3])))[:,0].sum()


def staples(z,P):
    loops=z[P].copy()
    loops[:,2:]=inv(loops[:,2:])
    out=np.zeros_like(z)
    for i in range(4):
        r=mul(mul(loops[:,(i+1)%4],loops[:,(i+2)%4]),loops[:,(i+3)%4])
        np.add.at(out,P[:,i],inv(r) if i<2 else r)
    return out


def hopf(nt,nphi):
    x,w=leggauss(nt)
    t=(x+1)/2
    phi=2*np.pi*np.arange(nphi)/nphi
    T,A,B=np.meshgrid(t,phi,phi,indexing="ij")
    states=np.stack((np.sqrt(T)*np.cos(A),np.sqrt(T)*np.sin(A),
                     np.sqrt(1-T)*np.cos(B),np.sqrt(1-T)*np.sin(B)),axis=-1).reshape(-1,4)
    weight=np.repeat(w/(2*nphi**2),nphi**2)
    return states,weight


def moments(v):
    r=np.linalg.norm(v,axis=1)
    Z,trans=sphere(r)
    axis=np.divide(v,r[:,None],out=np.zeros_like(v),where=r[:,None]>0)
    longitudinal=1-3*trans-(r*trans)**2
    cov=trans[:,None,None]*np.eye(4)+(longitudinal-trans)[:,None,None]*np.einsum("ei,ej->eij",axis,axis)
    return Z,trans[:,None]*v,cov


def readout(z,X,Y,means,cov,c):
    mask=c
    mx=np.sum(X[mask]*means[mask])
    my=np.sum(Y[~mask]*z[~mask])+np.sum(Y[mask]*means[mask])
    corr=np.einsum("ei,eij,ej->",X[mask],cov[mask],Y[mask])
    return mx,my,corr


def deterministic(L):
    src,dst,color,P=geometry(L)
    rng=np.random.default_rng(2900+L)
    E=len(src)
    x,u,y,v=haar(rng,(4,E))
    zset=haar(rng,(2,E))
    hset=haar(rng,(2,L**3))
    points,w=hopf(12,24)
    max_action=max_moment=max_w=0.
    for beta,s,t in ((0.,.37,.78),(.65,.13,.82),(1.7,.94,.21)):
        left=x+s*(u-x)
        right=y+t*(v-y)
        copies=[]
        for z,h in zip(zset,hset):
            both=left+move(h,right,src,dst)
            X=beta*(u-x)
            Y=beta*move(h,v-y,src,dst)
            field=beta*(both+staples(z,P))
            Z,M,C=moments(field)
            directM=np.empty_like(M)
            directC=np.empty_like(C)
            for k,f in enumerate(field):
                weight=w*np.exp(points@f)
                norm=weight.sum()
                weight/=norm
                m=weight@points
                centered=points-m
                directM[k]=m
                directC[k]=centered.T@(weight[:,None]*centered)
                max_moment=max(max_moment,abs(norm-Z[k])/Z[k],max(abs(m-M[k])),
                               np.max(abs(directC[k]-C[k])))
            a,b=[],[]
            for c in range(6):
                mask=color==c
                new=z.copy()
                new[mask]=haar(rng,(sum(mask),))
                difference=beta*(magnetic(new,P)-magnetic(z,P)+np.sum((new-z)*both))
                max_action=max(max_action,abs(difference-np.sum((new-z)*field)))
                a.append(readout(z,X,Y,M,C,mask))
                b.append(readout(z,X,Y,directM,directC,mask))
            copies.append((np.array(a),np.array(b)))
        def observer(a,b):
            return np.sum((a[:,0]-b[:,0])*(a[:,1]-b[:,1])+a[:,2]+b[:,2])
        max_w=max(max_w,abs(observer(copies[0][0],copies[1][0])-observer(copies[0][1],copies[1][1])))
    assert max_action<1e-10 and max_moment<1e-8 and max_w<1e-7,(max_action,max_moment,max_w)
    return max_action,max_moment,max_w


def haar_pilot(out):
    src,dst,_,_=geometry(2)
    E=len(src)
    rng=np.random.Generator(np.random.PCG64(292024))
    values=[]
    for _ in range(128):
        n=256
        A=haar(rng,(n,E))-haar(rng,(n,E))
        B=haar(rng,(n,E))-haar(rng,(n,E))
        z,z2=haar(rng,(2,n,E))
        h,h2=haar(rng,(2,n,8))
        Y,Y2=move(h,B,src,dst),move(h2,B,src,dst)
        W=(A*(z-z2)).sum(axis=(1,2))*((Y*z).sum(axis=(1,2))-(Y2*z2).sum(axis=(1,2)))
        V=(A*(Y+Y2)).sum(axis=(1,2))/4
        values.append([W.mean(),V.mean(),np.mean(W*W),np.mean(V*V)])
    data=np.array(values)
    theoretical=[0,0,E*E,E/8]
    result={}
    for col,name in enumerate(("raw_mean","color_mean","raw_second","color_second")):
        m=float(data[:,col].mean())
        se=float(data[:,col].std(ddof=1)/math.sqrt(128))
        delta=(m-theoretical[col])/se
        result[name]=dict(mean=m,se=se,target=theoretical[col],standardized=delta,within_three=abs(delta)<=3)
    with (out/"color-haar-292024.json").open("x") as f:
        json.dump(result,f,indent=2)
    with (out/"color-haar-292024-groups.tsv").open("x") as f:
        np.savetxt(f,data,delimiter="\t",fmt="%.17g",header="raw\tcolor\traw_squared\tcolor_squared",comments="")
    print(json.dumps(result))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--haar-pilot",type=Path)
    args=parser.parse_args()
    if args.haar_pilot is not None:
        haar_pilot(args.haar_pilot)
    else:
        print("spatial_L\tmax_action_error\tmax_moment_error\tmax_force_observer_error")
        for size in (2,4):
            print(size,*(f"{e:.3e}" for e in deterministic(size)),sep="\t")
