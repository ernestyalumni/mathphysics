"""Independent finite-link path sum and complex Wilson transfer controls."""
from fractions import Fraction as Q
from itertools import product

import numpy as np


# Each slice has two spatial sites. There are three positive spatial links at each.
slices=list(product((-1,1), repeat=6))
gauges=list(product((-1,1), repeat=2))
SIZE=len(slices)
def step(x,i):
    return 1-x if i==0 else x

def link(x,i):
    return 3*x+i

def magnetic(x):
    return sum(x[link(j,a)]*x[link(step(j,a),b)]*x[link(step(j,b),a)]*x[link(j,b)]==1
               for j in range(2) for a in range(3) for b in range(a+1,3))

def slab(x,h,y):
    walls=[x[link(j,a)]*h[step(j,a)]*y[link(j,a)]*h[j] for j in range(2) for a in range(3)]
    w=2**(magnetic(x)+magnetic(y)+2*sum(c==1 for c in walls))
    a,b,c=x[link(0,1)],y[link(1,2)],walls[0]
    return w,(2+a+3*b*c,c+2*a*b+a)

def build():
    t,d,e,dr,er=[np.zeros((SIZE,SIZE),dtype=object) for _ in range(5)]
    for i,x in enumerate(slices):
        for j,y in enumerate(slices):
            for h in gauges:
                w,(a,b)=slab(x,h,y)
                _,(f,g)=slab(y,h,x)
                t[i,j]+=w
                d[i,j]+=w*a
                e[i,j]+=w*b
                dr[i,j]+=w*f
                er[i,j]-=w*g
    assert np.array_equal(t,t.T)
    assert np.array_equal(dr,d.T) and np.array_equal(er,-e.T)
    assert not np.array_equal(d,dr) and np.any(e!=0)
    return t,(d,e)

def direct_two_times():
    # This path never calls slab(), magnetic(), or the transfer-matrix construction.
    # Encode the four positive links at every 4D spacetime vertex directly.
    ids=np.arange(65536,dtype=np.int64)
    u=(1-2*((ids[:,None]>>np.arange(16))&1)).reshape(-1,2,2,4)
    def shift(t,x,i):
        return (1-t if i==3 else t,1-x if i==0 else x)
    def face(t,x,a,b):
        ta,xa=shift(t,x,a)
        tb,xb=shift(t,x,b)
        return u[:,t,x,a]*u[:,ta,xa,b]*u[:,tb,xb,a]*u[:,t,x,b]
    good=sum((face(t,x,a,b)==1).astype(np.int64) for t in range(2) for x in range(2)
             for a in range(4) for b in range(a+1,4))
    weight=(1 << (2*good)).astype(object)
    def marked(t,reverse):
        left,right=(1-t,t) if reverse else (t,1-t)
        a,b,c=u[:,left,0,1],u[:,right,1,2],face(t,0,0,3)
        return 2+a+3*b*c,(c+2*a*b+a)*(-1 if reverse else 1)
    a,b=marked(0,False)
    c,d=marked(1,True)
    return sum(weight),sum(weight*a),sum(weight*b),sum(weight*(a*c-b*d)),sum(weight*(a*d+b*c))

def times(a,b):
    x,y=a
    z,w=b
    return x@z-y@w,x@w+y@z

def dagger(a):
    return a[0].T,-a[1].T

def trace(a):
    return int(a[0].trace()),int(a[1].trace())

def simple(a):
    return a,np.zeros_like(a)

def vacuum_box(t,source,d,depth=64):
    # Strict positivity encloses each Perron component relative to component zero:
    # (T^k u)_i / (T^k u)_0 is a positive weighted mean of column ratios.
    mat=np.linalg.matrix_power(t,depth)
    scale=2**80
    lo=np.array([min(scale*int(v)//int(w) for v,w in zip(row,mat[0])) for row in mat],dtype=object)
    hi=np.array([max(-((-scale*int(v))//int(w)) for v,w in zip(row,mat[0])) for row in mat],dtype=object)
    u=mat.sum(axis=1)
    tu=t @ u
    low=min(Q(int(v),int(w)) for v,w in zip(tu,u))
    high=max(Q(int(v),int(w)) for v,w in zip(tu,u))
    # Round outward before raising to powers; eigenvector normalization cancels.
    low=Q((low*scale).__floor__(),scale)
    high=Q((high*scale).__ceil__(),scale)
    denom=(Q(int(lo@lo))*low**d,Q(int(hi@hi))*high**d)
    bounds=[]
    for m in source:
        pos=np.maximum(m,0)
        neg=np.minimum(m,0)
        lower=int(lo@(pos@lo) + hi@(neg@hi))
        upper=int(hi@(pos@hi) + lo@(neg@lo))
        endpoints=[Q(q)/z for q in (lower,upper) for z in denom]
        bounds.append((min(endpoints),max(endpoints)))
    return low,high,bounds

def run():
    t,D=build()
    direct=direct_two_times()
    Z=int((t@t).trace())
    pair=times(D,dagger(D))
    grouped=(Z,*trace(times(D,simple(t))),*trace(pair))
    assert direct==grouped
    assert trace(times(D,D))!=trace(pair)
    assert grouped[1]!=Q(grouped[1],Z)
    print("Independent period-two sums agree for 65536 fields",
          "Z",Q(Z,256**2),"first",Q(grouped[1],Z),Q(grouped[2],Z))
    # Period twelve, one strictly positive slice between reflected compound copies.
    B=12
    powers=[np.linalg.matrix_power(t,j) for j in range(B+1)]
    part=int(powers[B].trace())
    A=times(times(dagger(D),simple(powers[2])),D)
    for source,duration in ((D,1),(A,4)):
        r=1
        first=trace(times(simple(powers[B-duration]),source))
        x,y=[Q(z,part) for z in first]
        circ=times(times(times(simple(powers[r]),source),simple(powers[B-2*duration-r])),dagger(source))
        j,jimag=trace(circ)
        assert jimag==0
        second=Q(j,part)
        undo=times(times(dagger(source),simple(powers[r])),times(source,simple(powers[B-2*duration-r])))
        assert trace(undo)==(j,0)
        if duration==4:
            factors=[dagger(D),simple(t),simple(t),D]
            pairs=factors+[simple(t)]*(B-2*duration-r)+[dagger(k) for k in reversed(factors)]+[simple(t)]*r
            expanded=pairs[0]
            for k in pairs[1:]:
                expanded=times(expanded,k)
            assert trace(expanded)==(j,0)
        l,h,(re,im)=vacuum_box(t,source,duration)
        lhs=max((v-x)**2 for v in re)+max((v-y)**2 for v in im)
        rhs=(Q(part)/h**B-1)*(second-x*x-y*y)
        assert Q(part)>h**B and second>=x*x+y*y and lhs<=rhs
        print("period",B,"source width",duration,"reflected gap",r,
              "vacuum real width",float(re[1]-re[0]),"imag width",float(im[1]-im[0]),
              "upper squared error",float(lhs),"lower variance bound",float(rhs))

if __name__=="__main__":
    run()
