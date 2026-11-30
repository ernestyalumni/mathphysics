"""All-state finite nonabelian control and a microscopic differentiated slab."""
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from functools import reduce
from itertools import product
from math import factorial, gcd, log
from pathlib import Path
from runpy import run_path

import numpy as np
from numpy.polynomial.legendre import leggauss

previous=run_path(str(Path(__file__).resolve().parents[1]/"YM-R13"/"check_quaternion.py"))
mul,inv,energy,spatial=[previous[key] for key in ("mul","inverse","energy","spatial")]
direct=previous["z2"]
G=range(8)
configs=tuple(product(G,repeat=3))


def conj(x,g):
    return tuple(mul(mul(g,u),inv(g)) for u in x)


def orbit(x):
    return min(conj(x,g) for g in G)


counts=Counter(orbit(x) for x in configs)
states=tuple(counts)
index={x:i for i,x in enumerate(states)}
mult=np.array([counts[x] for x in states])
mag=np.array([spatial(x) for x in states])
assert sum(sum(conj(x,g)==x for x in configs) for g in G)==8*len(states)
assert len(states)==176 and sum(mult)==512 and np.all(mag%2==0)
metric=np.array([[energy(mul(x,inv(y))) for y in G] for x in G])
twists=np.array([[conj(z,g) for g in G] for z in states])


def kinetic_energy(x):
    return sum(metric[x[i],twists[:,:,i]] for i in range(3))


def one_step(r):
    # r=exp(-beta); multiplying each full time slice by a common scalar cancels.
    a,b=r.numerator,r.denominator
    w=np.array([a**k*b**(12-k) for k in range(13)],dtype=object)
    rows=[]
    for i,x in enumerate(states):
        total=(mag[i]+mag[:,None])//2+kinetic_energy(x)
        rows.append(mult*w[total].sum(axis=1))
    m=np.array(rows,dtype=object)
    assert np.array_equal(mult[:,None]*m,m.T*mult[None,:])
    # Separate one-slice full-link sum includes the temporal holonomy explicitly.
    four=((x,y,z,t) for x,y,z in configs for t in G)
    raw=sum(w[sum(previous["loop_energy"](row[i],row[j]) for i in range(4) for j in range(i))]
            for row in four)
    assert m.trace()==raw
    for x in (states[7],states[55],states[-1]):
        assert np.array_equal(np.sort(kinetic_energy(x),axis=1),
                              np.sort(kinetic_energy(conj(x,2)),axis=1))
    return m//reduce(gcd,m.flat)


def mean_log_interval(mass):
    z=int(mass.sum())
    row=mass.sum(axis=1)
    coeff=Counter()
    for i in range(len(row)):
        for j in range(len(row)):
            w=int(mass[i,j])
            coeff[w]+=w*z-int(row[i]*row[j])
    assert sum(coeff.values())==0
    lo=hi=Q(0)
    with localcontext() as ctx:
        ctx.prec=55
        for w,c in coeff.items():
            if not c:
                continue
            a,b=map(Q,direct.log_edges(w,ctx))
            lo+=min(c*a,c*b)
            hi+=max(c*a,c*b)
    return lo/(2*z*z),hi/(2*z*z)


def covariance(beta,ends,order):
    x,y,u,v=ends
    ax,ay,au,av=[-beta*kinetic_energy(i) for i in (x,y,u,v)]
    left,right=au-ax,av-ay
    nodes,weights=leggauss(order)
    sgrid,weights=(nodes+1)/2,weights/2
    def table(base,force):
        out=[]
        for s in sgrid:
            w=np.exp(base+s*force)
            z=w.sum(axis=1)
            out.append((z,(w*force).sum(axis=1)/z))
        return out
    L,R=table(ax,left),table(ay,right)
    middle=mult*np.exp(-beta*mag)
    total=0.
    for (u,X),s in zip(L,weights):
        for (v,Y),t in zip(R,weights):
            w=middle*u*v
            w/=w.sum()
            total+=s*t*(w@((X-w@X)*(Y-w@Y)))
    return total


def test_geometry(r,half):
    id3=(0,0,0)
    central=(4,4,4)
    a,b,c,d=(1,2,3),(0,2,3),(2,3,1),(1,6,7)
    cases=[(id3,id3,central,central),(id3,a,b,c),(a,b,c,d),
           (conj(a,3),conj(b,1),conj(c,2),conj(d,1)),(a,b,a,c)]
    error=0.
    for ends in cases:
        i,j,k,l=[index[orbit(v)] for v in ends]
        ratio=Q(int(half[i,j]*half[k,l]),int(half[i,l]*half[k,j]))
        exact=log(ratio)
        for order in (12,20):
            error=max(error,abs(covariance(-log(r),ends,order)-exact))
    return error


if __name__=="__main__":
    print("exp_beta\tb\tcost\tdefect\tlinear_upper\tenclosure_width\twide_seed\tlinear_pass\tmax_b2_response_error")
    # The alternating exponential series brackets the threshold using rationals.
    y=Q(1,45)
    exp_low=sum((-y)**k/factorial(k) for k in range(16))
    exp_high=exp_low+y**16/factorial(16)
    thresh_lo,thresh_hi=1-exp_high,1-exp_low
    for r in (Q(2,3),Q(1,2),Q(1,3)):
        m=one_step(r)
        for b in (2,3,4):
            half=np.linalg.matrix_power(m,b)
            mass=half*half.T
            short=half@half
            z,z2=int(mass.sum()),int((short*short.T).sum())
            assert z==short.trace()
            costlo,costhi=direct.cost_interval(z,z2)
            defect=1-Q(z2,z*z)
            lo,hi=mean_log_interval(mass)
            assert lo>=defect and hi-lo<Q(1,10**48)
            truepass=Q(costhi)<Q(1,45)
            assert truepass or Q(costlo)>Q(1,45)
            pass_upper=hi<thresh_lo
            assert pass_upper or lo>thresh_hi
            assert not pass_upper or truepass
            error=test_geometry(r,half) if b==2 else None
            if error is not None:
                assert error<1e-9,error
            print(1/r,b,f"{costhi:.10f}",f"{float(defect):.10f}",f"{float(hi):.10f}",
                  f"{float(hi-lo):.1e}",truepass,pass_upper,"-" if error is None else f"{error:.2e}",
                  sep="\t",flush=True)
