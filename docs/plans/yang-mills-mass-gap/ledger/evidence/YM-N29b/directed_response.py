#!/usr/bin/env python3
"""Integer positive-network enclosures for the N29b anisotropic response."""
import argparse
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import factorial, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"YM-N29"))
from vertex_tables import edge_states, faces, graph, vertex_weight

SCALE = 1 << 80
EDGES = 20
FACES = 11
DENOMINATOR = SCALE**EDGES


def series_i(n, t):
    z = (t/2)**2
    term = (t/2)**n/factorial(n)
    total = term
    for m in range(1, 32):
        term *= z/(m*(n+m))
        total += term
    omitted = term*z/(32*(n+32))
    ratio = z/(33*(n+33))
    assert ratio < 1
    return total, total+omitted/(1-ratio)


@lru_cache(maxsize=None)
def electric_bounds(t, maximum):
    denominator = series_i(1, t)
    result = [(Q(1), Q(1))]
    for n in range(1, maximum+1):
        lower, upper = series_i(n+1, t)
        result.append((lower/denominator[1], upper/denominator[0]))
    return result


def full_tail(t, p, cap):
    bounds = electric_bounds(t, 24)
    values = [(n+1)**2*upper**p for n, (_, upper) in enumerate(bounds)]
    n = 25
    first = (n+1)**2 * ((t/2)**n/factorial(n+1))**p
    ratio = Q((n+2)**2, (n+1)**2)*(t/(2*(n+2)))**p
    assert ratio < 1
    rest = first/(1-ratio)
    s = sum(values)+rest
    tail = sum(values[cap+1:])+rest
    return EDGES*s**(EDGES-1)*tail


def round_factor(value, upper):
    n, d = value.numerator*SCALE, value.denominator
    assert n >= 0
    return -((-n)//d) if upper else n//d


def network_integer(t, p, cap, face, lag, upper):
    nx = 2
    marked = faces(nx)[face] if face else set()
    _, edges = graph(nx)
    options = {edge: edge_states(edge, marked, cap, lag) for edge in edges}
    options[None] = [(0,0)]
    if any(not v for v in options.values()):
        return 0
    a = [pair[int(upper)] for pair in electric_bounds(t, cap+1)]

    def weight(edge, pair):
        n,q = pair
        if edge in marked:
            return Q(n+1,q+1)*a[n]**(p-lag)*a[q]**lag
        return a[n]**p

    weights = {edge: [weight(edge, pair) for pair in states]
               for edge, states in options.items()}
    slab_weights = []
    for x in range(nx):
        slab = [("x",x,i) for i in range(4)]
        slab_weights.append([[
            round_factor(v, upper) for v in weights[edge]]
            for edge in slab])

    planes = []
    for x in range(nx+1):
        factors = []
        for i in range(4):
            left=("x",x-1,i) if x else None
            right=("x",x,i) if x<nx else None
            prev=("s",x,(i+3)%4)
            onward=("s",x,i)
            incident=(left,right,prev,onward)
            tensor={}
            for a_left, l in enumerate(options[left]):
                for a_right, r in enumerate(options[right]):
                    matrix=[]
                    for m in options[prev]:
                        row=[]
                        for j,n in enumerate(options[onward]):
                            value=vertex_weight((l,r,m,n))*weights[onward][j]
                            if marked and x==0 and i==0:
                                value *= Q(1,4)
                            row.append(round_factor(value, upper))
                        matrix.append(row)
                    tensor[a_left,a_right]=matrix
            factors.append(tensor)
        planes.append(factors)

    def slice_value(x, left, right):
        k0,k1,k2,k3=[planes[x][i][left[i],right[i]] for i in range(4)]
        result=0
        for s3,row0 in enumerate(k0):
            if not any(row0):
                continue
            for s1 in range(len(k2)):
                first=sum(a*k1[j][s1] for j,a in enumerate(row0) if a)
                if first:
                    second=sum(a*k3[j][s3] for j,a in enumerate(k2[s1]) if a)
                    result += first*second
        return result

    boundary=(0,0,0,0)
    left_states=[]
    right_states=[]
    for x,out in ((0,left_states),(1,right_states)):
        slab=slab_weights[x]
        for state in product(*(range(len(w)) for w in slab)):
            combined=prod(w[k] for w,k in zip(slab,state))
            if not combined:
                continue
            exterior=(slice_value(0,boundary,state) if x==0
                      else slice_value(2,state,boundary))
            if exterior:
                out.append((state,combined*exterior))
    total=0
    for left,lweight in left_states:
        for right,rweight in right_states:
            mid=slice_value(1,left,right)
            if mid:
                total += lweight*mid*rweight
    assert total >= 0
    return total


def network_bounds(t,p,cap,face=None,lag=0):
    lower=network_integer(t,p,cap,face,lag,False)
    upper=network_integer(t,p,cap,face,lag,True)
    assert 0<=lower<=upper
    return Q(lower,DENOMINATOR),Q(upper,DENOMINATOR)


def outward(interval, digits=18):
    scale=10**digits

    def fmt(value, upper):
        whole=(value.numerator*scale//value.denominator if not upper else
               -((-value.numerator*scale)//value.denominator))
        sign="-" if whole<0 else ""
        whole=abs(whole)
        return f"{sign}{whole//scale}.{whole%scale:0{digits}d}"

    return "["+fmt(interval[0],False)+","+fmt(interval[1],True)+"]"


def reduce_period(t,p,cap):
    z=network_bounds(t,p,cap)
    print("Z restricted",str(t),p,cap,outward(z),flush=True)
    total_lower,total_upper=Q(0),Q(0)
    for face,count in (("plane0",2),("plane1",1),("side0-0",8)):
        for lag in range(p//2+1):
            multiplicity=1 if lag==0 or 2*lag==p else 2
            b=network_bounds(t,p,cap,face,lag)
            print("B",str(t),p,cap,face,lag,outward(b),flush=True)
            total_lower += count*multiplicity*b[0]
            total_upper += count*multiplicity*b[1]
    r=(p*total_lower,p*total_upper)
    z_tail=full_tail(t,p,cap)
    r_tail=p*FACES*(z_tail+(p-1)*full_tail(t,p,cap-1))
    print("R restricted",str(t),p,cap,outward(r),flush=True)
    print("Z spin tail <=" ,outward((0*z_tail,z_tail)),flush=True)
    print("R spin tail <=" ,outward((0*r_tail,r_tail)),flush=True)
    return (z[0],z[1]+z_tail),(r[0],r[1]+r_tail)


def hyperbolic_upper(z, odd):
    value=Q(0)
    for k in range(24):
        exponent=2*k+odd
        value+=z**exponent/factorial(exponent)
    exponent=48+odd
    omitted=z**exponent/factorial(exponent)
    ratio=z*z/((exponent+1)*(exponent+2))
    assert ratio < 1
    return value+omitted/(1-ratio)


def remainder_bound(z):
    c=hyperbolic_upper(z,0)
    h=hyperbolic_upper(z,1)
    result=c**11+2*h**6*c**5+h**10*c-1-Q(11,2)*z*z
    assert result >= 0
    return result


def exp_interval(x):
    value=sum((x**n/factorial(n) for n in range(33)),Q(0))
    omitted=x**33/factorial(33)
    ratio=x/34
    assert ratio < 1
    return value,value+omitted/(1-ratio)


def trace_interval(z,r,p,s):
    delta=remainder_bound(p*abs(s))
    return (z[0]+s*s*r[0]/2-z[1]*delta,
            z[1]+s*s*r[1]/2+z[1]*delta)


def classify(w,d):
    el,eu=exp_interval(d)
    if w[0]>=1/el:
        return "PASSES_OPEN_PATCH"
    if w[1]<1/eu:
        return "EXCLUDES_OPEN_PATCH"
    return "UNRESOLVED"


def point(t,cap):
    p=6
    z1,r1=reduce_period(t,p,cap)
    z2,r2=reduce_period(t,2*p,cap)
    for s in (Q(0),Q(1,400),Q(1,200),Q(1,100),Q(1,50)):
        a=trace_interval(z1,r1,p,s)
        b=trace_interval(z2,r2,2*p,s)
        if a[0]<=0 or b[0]<=0:
            print("W",str(t),cap,str(s),"UNRESOLVED_NONPOSITIVE_LOWER",flush=True)
            continue
        w=(b[0]/a[1]**2,b[1]/a[0]**2)
        print("W",str(t),cap,str(s),outward(w),
              classify(w,Q(1,45)),classify(w,Q(1,80)),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--point",choices=("primary","control"),required=True)
    args=parser.parse_args()
    if args.point=="primary":
        point(Q(11949,5000),2)
    else:
        point(Q(1),1)


if __name__=="__main__":
    main()
