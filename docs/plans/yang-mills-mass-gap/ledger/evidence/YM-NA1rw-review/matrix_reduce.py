"""Independent NA1rw local exploratory reducer. The sealed file is streamed exactly once."""
import argparse
import json
from itertools import combinations
from math import sqrt
from pathlib import Path

import numpy as np

import fork_input as raw
from fork_pencil import TAU, metric, spectra

NAMES = ("L","U","G","D")
BLOCKS = 25


def directions(d):
    eye = np.eye(d)
    vectors = list(eye)
    names = [f"e{i}" for i in range(d)]
    for i,j in combinations(range(d),2):
        for sign,char in ((1,"+"),(-1,"-")):
            vectors.append((eye[i]+sign*eye[j])/sqrt(2))
            names.append(f"e{i}{char}e{j}")
    return names,np.array(vectors)


def moments(obs, samples, weights, dirs):
    f1,f2,g1,g2 = samples
    diff, b, c = f1-f2,obs-g1,obs-g2
    v1,v2 = obs-f1,obs-f2
    def outer(x,y):
        return (x.T*weights)@y/len(weights)
    def mirror(a):
        return np.triu(a)+np.triu(a,1).T
    lower = mirror(outer(diff,diff)/2)
    mixed = outer(b,c)
    upper = mirror((mixed+mixed.T)/2)
    old = mirror((outer(v1,v1)+outer(v2,v2))/4)
    mats = np.array([lower,upper,upper-lower,old])
    # Direct scalar oracle projects each copy before any subtraction.
    o = dirs@obs
    fi,se,ex,ey = samples@dirs.T
    l = (fi-se)**2/2
    u = (o-ex)*(o-ey)
    old_scalar = ((o-fi)**2+(o-se)**2)/4
    direct = np.stack([(weights[:,None]*a).mean(axis=0) for a in (l,u,u-l,old_scalar)])
    return mats,direct


def jack(values):
    if values[0] is None or any(x is None for x in values[1:]):
        return dict(estimate=values[0],se=None)
    replicates = np.asarray(values[1:])
    delta = replicates-replicates.mean(axis=0)
    return dict(estimate=values[0],se=np.sqrt((BLOCKS-1)/BLOCKS*np.sum(delta**2,axis=0)))


def require_close(a,b):
    if a is None or b is None:
        if a is not b:
            raise ValueError("directional null mismatch")
    elif np.any(np.abs(a-b)>1e-9*np.maximum(1,np.maximum(np.abs(a),np.abs(b)))):
        raise ValueError("direct and quadratic directional reductions differ")


def calculate(obs,mats,scalars,dirs,block_of):
    all_stats = []
    observed_proj = obs@dirs.T
    for skip in [-1,*range(BLOCKS)]:
        ix = block_of != skip
        o, projected = obs[ix],observed_proj[ix]
        mu = o.mean(axis=0)
        centered = o-mu
        cov = centered.T@centered/(len(o)-1)
        matrix = dict(zip(NAMES,mats[ix].mean(axis=0)),Gamma=cov)
        variances = ((projected-projected.mean(axis=0))**2).sum(axis=0)/(len(o)-1)
        scalar = dict(zip(NAMES,scalars[ix].mean(axis=0)),variance=variances)
        form = {("variance" if k=="Gamma" else k):np.einsum("ij,ij->i",dirs@a,dirs)
                for k,a in matrix.items()}
        for stats in (scalar,form):
            for k in NAMES:
                stats[k+"_ratio"] = [n/v if v>0 else None for n,v in zip(stats[k],stats["variance"])]
        all_stats.append((mu,matrix,scalar,form))
    return all_stats


def report(obs,mats,scalars,dirs,labels,width):
    n = len(obs)
    raw.demand(n>=BLOCKS,"too few outer observations")
    stats = calculate(obs,mats,scalars,dirs,BLOCKS*np.arange(n)//n)
    matrices = {k:jack([m[k] for _,m,_,_ in stats]) for k in stats[0][1]}
    lower,upper = raw.bounds(width,dirs)
    readings = []
    for j,(label,d) in enumerate(zip(labels,dirs)):
        values = {}
        for k in stats[0][2]:
            direct = jack([s[k][j] for _,_,s,_ in stats])
            forms = jack([s[k][j] for _,_,_,s in stats])
            for field in direct:
                require_close(direct[field],forms[field])
            values[k]=direct
        readings.append(dict(name=label,coefficients=d,range_lower=lower[j],range_upper=upper[j],
                             statistics=values))
    cov = stats[0][1]["Gamma"]
    eigen,threshold,retained = metric(cov)
    rank = retained.shape[1]
    basis = np.eye(len(cov)) if rank==len(cov) else retained
    spec = [spectra(m,basis) for _,m,_,_ in stats]
    pencils = {k:jack([p[k] for p,_,_,_ in spec]) for k in spec[0][0]}
    diagnostics = {}
    for k,key,flag,sign in (("L","lower_min_minus_3se","positive_lower",-1),
                            ("M_delta","margin_min_minus_3se","nonnegative_margin",-1),
                            ("G","gap_min_plus_3se","negative_gap_review",1)):
        est,se = pencils[k]["estimate"],pencils[k]["se"]
        value = None if se is None else est[0]+sign*3*se[0]
        diagnostics[key]=value
        diagnostics[flag] = None if value is None else {
            "L":value>0,"M_delta":value>=0,"G":value<0}[k]
    return dict(outer_mean=jack([mu for mu,_,_,_ in stats]),matrices=matrices,directions=readings,
                rank=dict(eigenvalues=eigen,relative_threshold=TAU,threshold=threshold,retained_rank=rank,
                          condition_number=eigen[-1]/eigen[-rank] if rank else None,
                          mode="ZERO_METRIC" if not rank else "FULL_SPAN" if rank==len(cov) else "RANGE_RESTRICTED",
                          whitening_error=spec[0][2],defined_replicates=sum(s[3] for s in spec[1:])),
                pencils=pencils,relative_gap_max=jack([s[1] for s in spec]),spectral_diagnostics=diagnostics)


def reduce(path):
    labels,dirs = directions(6)
    obs = np.empty((1775,6))
    mats = np.empty((1775,4,6,6))
    scalar = np.empty((1775,4,len(dirs)))
    def consume(i,o,s,w):
        obs[i]=o
        mats[i],scalar[i]=moments(o,s,w,dirs)
    hdr = raw.ingest(path,consume)
    result = report(obs,mats,scalar,dirs,labels,8)
    return dict(raw_sha256=raw.SEAL,header=hdr,level=0,steps=5,components=raw.FEATURES,blocks=BLOCKS,**result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--controls",action="store_true")
    mode.add_argument("--raw",type=Path)
    args=parser.parse_args()
    if args.controls:
        from fork_controls import run
        run()
    else:
        print(json.dumps(reduce(args.raw),allow_nan=False,
                         default=lambda v:v.tolist() if isinstance(v,np.ndarray) else v.item()))
