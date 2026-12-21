"""Exact J=4 spin polynomials in the monic Cartesian normal form. No chart input."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, gcd, lcm

# Local monomials pack the four exponents in three bits each (max total degree 4).
A,B,C,D = (1,8,64,512)
BLOCK = 4096
KEYS = tuple(js+rs for js in product(range(5),repeat=3)
             for rs in product(*(range(0,2*j+1,2) for j in js))
             if abs(rs[0]-rs[1])<=rs[2]<=rs[0]+rs[1])
UNIT = {0:(1,0)}


@cache
def reduce_local(key):
    if key//D<2:
        return ((key,1),)
    out=defaultdict(int)
    base=key-2*D
    for shift,coeff in ((0,1),(2*A,-1),(2*B,-1),(2*C,-1)):
        for index,val in reduce_local(base+shift):
            out[index]+=coeff*val
    return tuple((k,v) for k,v in out.items() if v)


def accumulate(out,k,re,im):
    x,y=out.get(k,(0,0))
    out[k]=(x+re,y+im)


def product_complex(left,right):
    out={}
    for k,(a,b) in left.items():
        for j,(c,d) in right.items():
            accumulate(out,k+j,a*c-b*d,a*d+b*c)
    return {k:v for k,v in out.items() if v!=(0,0)}


# D^j columns are coefficients in the product of two transformed spinor forms.
# Build powers by successively multiplying one spinor, collecting row indices.
@cache
def representation(j,col):
    entry=({A:(1,0),B:(0,1)},{C:(-1,0),D:(0,1)},
           {C:(1,0),D:(0,1)},{A:(1,0),B:(0,-1)})
    rows=[UNIT]
    for first,second in ([(entry[0],entry[1])]*(j-col)+[(entry[2],entry[3])]*col):
        updated=[{} for _ in range(len(rows)+1)]
        for i,poly in enumerate(rows):
            for dest,factor in ((i,first),(i+1,second)):
                for k,(x,y) in product_complex(poly,factor).items():
                    accumulate(updated[dest],k,x,y)
        rows=updated
    result=[]
    for poly in rows:
        out={}
        for k,(x,y) in poly.items():
            for n,c in reduce_local(k):
                accumulate(out,n,x*c,y*c)
        result.append({k:v for k,v in out.items() if v!=(0,0)})
    return result


@cache
def embedding(n,m,r):
    k=(n+m-r)//2
    highest={(i,k-i):Q((-1)**i*comb(k,i)) for i in range(k+1)}
    columns=[highest]
    for a in range(r):
        out=defaultdict(Q)
        for (i,j),v in columns[-1].items():
            if i<n:
                out[i+1,j]+=v*(n-i)/(r-a)
            if j<m:
                out[i,j+1]+=v*(m-j)/(r-a)
        columns.append({k:v for k,v in out.items() if v})
    return columns


def intize(polys):
    den=lcm(*(v.denominator for p in polys for xy in p.values() for v in xy))
    return den,[{k:(int(x*den),int(y*den)) for k,(x,y) in p.items() if x or y} for p in polys]


@cache
def local_color(j,r):
    polys=[]
    for vec in embedding(j,j,r):
        norm=sum(v*v/(comb(j,i)*comb(j,k)) for (i,k),v in vec.items())
        poly={}
        for (i,k),v in vec.items():
            # Gram inverse on the input pairing cancels the second binomial;
            # the alternating self-duality reverses its matrix column.
            weight=v*(-1)**(j-k)/(comb(j,i)*norm)
            for mon,(x,y) in representation(j,j-k)[i].items():
                accumulate(poly,mon,x*weight,y*weight)
        polys.append(poly)
    return intize(polys)


@cache
def singlet(r,s,t,euclidean=False):
    vector={}
    for k,layer in enumerate(embedding(r,s,t)):
        for (a,b),v in layer.items():
            vector[a,b,t-k]=v*(-1)**k*comb(t,k)
    dual={key:v/(1 if euclidean else comb(r,key[0])*comb(s,key[1])*comb(t,key[2]))
          for key,v in vector.items()}
    norm=sum(vector[k]*v for k,v in dual.items())
    dual={k:v/norm for k,v in dual.items()}
    den=lcm(*(v.denominator for v in dual.values()))
    return den,[(k,int(v*den)) for k,v in dual.items()]


def canonical(poly,scale):
    poly={k:v for k,v in poly.items() if v!=(0,0)}
    factor=scale
    for x,y in poly.values():
        factor=gcd(factor,gcd(x,y))
    if factor>1:
        return scale//factor,{k:(x//factor,y//factor) for k,(x,y) in poly.items()}
    return scale,poly


def fourier(key,euclidean=False):
    spins=key[:3]
    colors=key[3:]
    (d1,p),(d2,q),(d3,r)=(local_color(j,c) for j,c in zip(spins,colors))
    d4,dual=singlet(*colors,euclidean)
    out={}
    for (u,v,w),weight in dual:
        for i,(a,b) in p[u].items():
            for j,(c,d) in q[v].items():
                base=i+BLOCK*j
                x,y=weight*(a*c-b*d),weight*(a*d+b*c)
                for k,(e,f) in r[w].items():
                    accumulate(out,base+BLOCK**2*k,x*e-y*f,x*f+y*e)
    return canonical(out,d1*d2*d3*d4)


def controls():
    if len(KEYS)!=1359 or len(set(KEYS))!=1359:
        raise ValueError("Fourier dimension")
    for j,expect in ((0,(1,UNIT)),(2,(3,{2*A:(4,0),0:(-1,0)})),
                     (4,(5,{4*A:(16,0),2*A:(-12,0),0:(1,0)}))):
        if fourier((j,0,0,0,0,0))!=expect:
            raise ValueError("radial trace mismatch")
    key=(1,1,0,2,2,0)
    if fourier(key)==fourier(key,True):
        raise ValueError("metric mutation undetected")
