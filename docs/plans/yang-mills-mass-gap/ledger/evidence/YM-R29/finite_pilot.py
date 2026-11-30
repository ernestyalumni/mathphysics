"""Fixed small-coupling exact-law rejection pilot on a periodic 2³×4 SU(2) lattice."""
import argparse
import json
import math
import time
from pathlib import Path
from runpy import run_path

import numpy as np

control=run_path(str(Path(__file__).with_name("color_control.py")))
haar,mul,inv,move,moments=[control[k] for k in ("haar","mul","inv","move","moments")]
src,dst,color,P=control["geometry"](2)
E,V=len(src),8
N=2048
BATCH=96


def magnetic(z):
    a,b,c,d=[z[...,P[:,i],:] for i in range(4)]
    # Re(a b c^-1 d^-1) = <a b,d c>.
    return (mul(a,b)*mul(d,c)).sum(axis=(-2,-1))


def outer(rng,beta,stats):
    chunks=[]
    got=0
    while got<N:
        size=BATCH
        if stats["outer_proposals"]+size>2_000_000:
            raise RuntimeError("registered outer proposal ceiling")
        z=haar(rng,(size,4,E))
        g=haar(rng,(size,4,V))
        time_faces=(z*move(g,np.roll(z,-1,axis=1),src,dst)).sum(axis=(1,2,3))
        spatial=magnetic(z).sum(axis=1)
        # 3 spatial and 3 time-like plaquettes per spacetime site.
        prob=np.exp(beta*(spatial+time_faces-6*4*V))
        assert max(prob)<1+1e-13
        accepted=z[rng.random(size)<prob]
        chunks.append(accepted[:,[0,2]])
        got+=len(accepted)
        stats["outer_proposals"]+=size
    pairs=np.concatenate(chunks)[:N]
    return pairs[:,0],pairs[:,1]


def bridge(rng,beta,left,right,stats):
    z=np.empty((N,E,4))
    h=np.empty((N,V,4))
    limit=3*V+(np.linalg.norm(left,axis=2)+np.linalg.norm(right,axis=2)).sum(axis=1)
    missing=np.arange(N)
    while len(missing):
        pending=[]
        for k in range(0,len(missing),BATCH):
            ids=missing[k:k+BATCH]
            n=len(ids)
            zz,hh=haar(rng,(n,E)),haar(rng,(n,V))
            energy=magnetic(zz)+(zz*(left[ids]+move(hh,right[ids],src,dst))).sum(axis=(1,2))
            prob=np.exp(beta*(energy-limit[ids]))
            assert max(prob)<1+1e-13
            ok=rng.random(n)<prob
            z[ids[ok]],h[ids[ok]]=zz[ok],hh[ok]
            pending.append(ids[~ok])
            stats["inner_proposals"]+=n
        missing=np.concatenate(pending)
    return z,h


def observe(beta,z,h,left,right,fx,fy):
    n=len(z)
    X=beta*fx
    Y=beta*move(h,fy,src,dst)
    actual_x=(X*z).sum(axis=2)
    actual_y=(Y*z).sum(axis=2)
    raw=np.column_stack((actual_x.sum(axis=1),actual_y.sum(axis=1)))
    field=beta*(np.array([control["staples"](v,P) for v in z])+left+move(h,right,src,dst))
    _,m,c=moments(field.reshape(-1,4))
    m=m.reshape(n,E,4)
    c=c.reshape(n,E,4,4)
    expect_x=(X*m).sum(axis=2)
    expect_y=(Y*m).sum(axis=2)
    cov=np.einsum("nei,neij,nej->ne",X,c,Y)
    colors=[]
    for j in range(6):
        mask=color==j
        lx=expect_x[:,mask].sum(axis=1)
        tx=actual_x[:,~mask].sum(axis=1)+lx
        ty=actual_y[:,~mask].sum(axis=1)+expect_y[:,mask].sum(axis=1)
        colors.append(np.array([lx,tx,ty,cov[:,mask].sum(axis=1)]))
    return raw,np.array(colors)


def run(beta,seed,output):
    start=time.monotonic()
    stats={"outer_proposals":0,"inner_proposals":0}
    rng=np.random.Generator(np.random.PCG64(seed))
    x,y=outer(rng,beta,stats)
    u,v=outer(rng,beta,stats)
    fx,fy=u-x,v-y
    s,t=rng.random((2,N,1,1))
    left,right=x+s*fx,y+t*fy
    samples=[]
    for _ in range(2):
        z,h=bridge(rng,beta,left,right,stats)
        samples.append(observe(beta,z,h,left,right,fx,fy))
    (a,c),(b,d)=samples
    raw=(a[:,0]-b[:,0])*(a[:,1]-b[:,1])/4
    add=c[:,3]+d[:,3]
    ordinary=((c[:,1]-d[:,1])*(c[:,2]-d[:,2])+add).mean(axis=0)/4
    split=((c[:,0]-d[:,0])*(c[:,2]-d[:,2])+add).sum(axis=0)/4
    values=np.array([raw,ordinary,split])
    groups=values.reshape(3,64,32).mean(axis=2)
    results={}
    for name,v,g in zip(("raw","whole_color_average","split"),values,groups):
        delta=g-groups[0]
        results[name]=dict(mean=float(g.mean()),se=float(g.std(ddof=1)/8),
                           sd=float(v.std(ddof=1)),paired=float(delta.mean()),
                           paired_se=float(delta.std(ddof=1)/8))
    ratio=results["raw"]["sd"]/results["split"]["sd"]
    stat=results["split"]
    data=dict(beta=beta,seed=seed,draws=N,results=results,sd_ratio=ratio,
              reduction_pass=ratio>=4,paired_pass=abs(stat["paired"])<=3*stat["paired_se"],
              seconds=time.monotonic()-start,**stats)
    with (output/f"color-finite-{seed}.json").open("x") as f:
        json.dump(data,f,indent=2)
    with (output/f"color-finite-{seed}-groups.tsv").open("x") as f:
        np.savetxt(f,groups.T,fmt="%.17g",delimiter="\t",header="raw\twhole_color_average\tsplit",comments="")
    print(json.dumps(data),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    for beta,seed in ((.01,291010),(.025,291025)):
        run(beta,seed,args.output)
