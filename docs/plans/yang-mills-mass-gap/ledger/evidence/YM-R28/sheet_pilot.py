"""Registered b=2 SU(2) sheet experiment for the single boundary covariance."""
import argparse
import itertools
import json
import math
import random
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

import numpy as np

here = Path(__file__).resolve().parent
endpoint = run_path(str(here.parent/"YM-R27"/"check_endpoint.py"))
series = endpoint["positive_series"]
chars = endpoint["chars"]
kernel = endpoint["kernel"]
dim = endpoint["DIM"]


def one_layer(beta):
    x = beta/2
    terms = [series(x**(d-1)/math.factorial(d),lambda j,d=d: x*x/((j+1)*(d+j+1)))
             for d in range(1,dim+2)]
    low,high = terms[0]
    intervals = [(Q(1),Q(1))]+[((l/high)**2,(u/low)**2) for l,u in terms[1:]]
    coeff = [float((l+u)/2) for l,u in intervals[:-1]]
    rounding = sum(d*d*max(abs(Q.from_float(c)-l),abs(Q.from_float(c)-u))
                   for d,(c,(l,u)) in enumerate(zip(coeff,intervals),1))
    d = dim+1
    tail = d*d*intervals[-1][1]/(1-x*x/(d*d))
    # Each normalized one-face weight >= exp(-beta)/b1. The one-layer
    # circle contains two faces. Composition and gauge averaging preserve the floor.
    exp_upper = series(Q(1),lambda j: beta/(j+1))[1]
    floor = 1/(exp_upper*high)**2
    assert floor>Q(1,10**6) and tail+rounding < floor/10**9
    return np.array(coeff),float(floor),float(tail+rounding)


def grid(n):
    angles = np.arange(1,n+1)*math.pi/(n+1)
    return np.array([chars(math.cos(t)) for t in angles]),2*np.sin(angles)**2/(n+1)


def tilted(ends,s,t,one,quadrature):
    states,weights = quadrature
    k = (ends*one)@states.T
    assert k.min()>0
    lx,ly,lu,lv=np.log(k)
    X,Y = lu-lx,lv-ly
    h = lx+ly+s*X+t*Y
    w = weights*np.exp(h-h.max())
    w /= w.sum()
    cov = w@((X-w@X)*(Y-w@Y))
    return cov,w,X,Y


def reference(n,four):
    states,w = grid(n)
    k = (states*four)@states.T
    pw = np.outer(w,w)*k*k
    pw /= pw.sum()
    h = pw.sum(axis=1)
    return float(np.sum((pw-np.outer(h,h))*np.log(k)))


def run(beta,seed,out):
    one,floor,err=one_layer(beta)
    four,*_=endpoint["coefficients"](beta)
    quad={n:grid(n) for n in (32,64,96)}
    stress=[]
    for ends in ((-1,1,1,-1),(-.91,-.43,.79,.61),(0,.85,-.12,-.93),(1,1,-1,-1)):
        e=np.array([chars(i) for i in ends])
        for s,t in itertools.product((0,.13,.5,.87,1),repeat=2):
            row=[float(tilted(e,s,t,one,quad[n])[0]) for n in (32,64,96)]
            stress.append(row)
    g=np.array(stress)
    d32=float(np.max(abs(g[:,0]-g[:,1])))
    d64=float(np.max(abs(g[:,1]-g[:,2])))
    if d64>1e-7:
        raise ValueError(f"registered presampling stop at beta={beta}: {d64!r}")
    ref64,ref96=(reference(n,four) for n in (64,96))
    rng=random.Random(seed)

    def haar():
        while True:
            x,y=rng.uniform(-1,1),rng.uniform(-1,1)
            if x*x+y*y<=1:
                return chars(x)

    def pair():
        while True:
            x,y=haar(),haar()
            k=kernel(x,y,four)
            assert 0<k<2
            if 4*rng.random()<k*k:
                return x,y,k

    rows=[]
    for _ in range(8192):
        x,y,a=pair()
        u,v,b=pair()
        ell=math.log(a*b/(kernel(x,v,four)*kernel(u,y,four)))
        cov,w,X,Y=tilted(np.array([x,y,u,v]),rng.random(),rng.random(),one,quad[64])
        cdf=np.cumsum(w)
        cdf[-1]=1.
        i,j=np.searchsorted(cdf,[rng.random(),rng.random()],side="right")
        rows.append((ell/2,cov/2,(X[i]-X[j])*(Y[i]-Y[j])/4))
    groups=np.array(rows).reshape(64,128,3).mean(axis=1)
    stats={}
    for col,name in enumerate(("outer_log","quadrature_cov","sampled_pair")):
        values=groups[:,col]
        diff=values-groups[:,0]
        mean=float(values.mean())
        se=float(values.std(ddof=1)/8)
        stats[name]=dict(mean=mean,se=se,paired_difference=float(diff.mean()),
                         paired_se=float(diff.std(ddof=1)/8),
                         within_three=abs(mean-ref96)<=3*se,precision=se<=1/240)
    result=dict(beta=str(beta),seed=seed,draws=8192,reference_64=ref64,reference_96=ref96,
                reference_pass=ref96<=-math.expm1(-1/45),floor=floor,kernel_error=err,
                stress_32_64=d32,stress_64_96=d64,estimates=stats)
    with (out/f"boundary-sheet-{seed}.json").open("x") as f:
        json.dump(result,f,indent=2)
    with (out/f"boundary-sheet-{seed}-groups.tsv").open("x") as f:
        np.savetxt(f,groups,fmt="%.17g",delimiter="\t",
                   header="outer_log\tquadrature_cov\tsampled_pair",comments="")
    print(json.dumps(result),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    for beta,seed in ((Q(12,5),2802401),(Q(4),2804001)):
        run(beta,seed,args.output)
