"""Independently resample one color from fields recovered by direct plaquette differences."""
import argparse
import json
import math
from pathlib import Path
from runpy import run_path

import numpy as np

pilot=run_path(str(Path(__file__).with_name("finite_pilot.py")))
haar,mul,inv=[pilot[k] for k in ("haar","mul","inv")]
src,dst,color,P,E,V=[pilot[k] for k in ("src","dst","color","P","E","V")]


def time_right(z,h,right):
    return mul(mul(z,h[dst]),mul(inv(right),inv(h[src])))[...,0]


def time_left(left,z):
    return mul(left,inv(z))[...,0]


def weight(z,h,left,right,beta):
    a,b,c,d=[z[P[:,i]] for i in range(4)]
    mag=mul(mul(a,b),mul(inv(c),inv(d)))[:,0].sum()
    return beta*(mag+time_left(left,z).sum()+time_right(z,h,right).sum())


def exact_fields(z,h,left,right,beta):
    out=np.zeros_like(z)
    for e in range(E):
        for k,axis in enumerate(np.eye(4)):
            a,b=z.copy(),z.copy()
            a[e],b[e]=axis,-axis
            out[e,k]=(weight(a,h,left,right,beta)-weight(b,h,left,right,beta))/2
    return out


def replacements(rng,fields,n):
    m=len(fields)
    ff=np.tile(fields,(n,1))
    r=np.linalg.norm(ff,axis=1)
    result=np.empty_like(ff)
    left=np.arange(n*m)
    while len(left):
        cand=haar(rng,(len(left),))
        ok=rng.random(len(left))<np.exp((cand*ff[left]).sum(axis=1)-r[left])
        result[left[ok]]=cand[ok]
        left=left[~ok]
    return result.reshape(n,m,4)


def run(beta,seed,output):
    rng=np.random.Generator(np.random.PCG64(seed))
    x,u,y,v=haar(rng,(4,E))
    left,right=x+.23*(u-x),y+.67*(v-y)
    z=haar(rng,(2,E))
    h=haar(rng,(2,V))
    fields=[exact_fields(zz,hh,left,right,beta) for zz,hh in zip(z,h)]
    cc=[pilot["observe"](beta,zz[None],hh[None],left[None],right[None],(u-x)[None],(v-y)[None])[1][:,:,0]
        for zz,hh in zip(z,h)]
    a,b=cc
    target=np.sum((a[:,0]-b[:,0])*(a[:,2]-b[:,2])+a[:,3]+b[:,3])/4
    blocks=[]
    for _ in range(128):
        total=np.zeros(256)
        for c in range(6):
            inside=color==c
            forces=[]
            for zz,hh,f in zip(z,h,fields):
                fresh=np.broadcast_to(zz,(256,E,4)).copy()
                fresh[:,inside]=replacements(rng,f[inside],256)
                X=beta*(time_left(u[inside],fresh[:,inside])-time_left(x[inside],fresh[:,inside])).sum(axis=1)
                Y=beta*(time_right(fresh,hh,v)-time_right(fresh,hh,y)).sum(axis=1)
                forces.append((X,Y))
            (X,Y),(U,Vv)=forces
            total+=(X-U)*(Y-Vv)/4
        blocks.append(total.mean())
    mean=float(np.mean(blocks))
    se=float(np.std(blocks,ddof=1)/math.sqrt(len(blocks)))
    d=(mean-float(target))/se
    result=dict(beta=beta,seed=seed,per_color=32768,target=float(target),
                estimate=mean,se=se,standardized=d,within_three=abs(d)<=3)
    with (output/f"color-audit-{seed}.json").open("x") as f:
        json.dump(result,f,indent=2)
    with (output/f"color-audit-{seed}-groups.tsv").open("x") as f:
        np.savetxt(f,blocks,fmt="%.17g",header="sum_conditioned_products",comments="")
    print(json.dumps(result),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    for beta,seed in ((.025,292501),(1.,292502)):
        run(beta,seed,args.output)
