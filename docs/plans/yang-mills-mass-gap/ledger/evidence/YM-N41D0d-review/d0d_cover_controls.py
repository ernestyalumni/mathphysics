"""Synthetic tests for the frozen D0d signed cover reader. Takes no physical input."""
from fractions import Fraction as Q
from itertools import product
from math import comb, prod

import d0d_signed_chart_review as c


def power_value(poly, point):
    return sum(a * prod(t**e for t,e in zip(point, key)) for key, a in poly.items())


def basis_vector(x):
    return [comb(4,k) * x**k * (1-x)**(4-k) for k in range(5)]


def tensor_value(arr, scale, point):
    vec = arr
    for x in reversed(point):
        weights = basis_vector(x)
        vec = [sum(v*w for v,w in zip(vec[i:i+5],weights)) for i in range(0,len(vec),5)]
    return Q(vec[0], scale)


def check_endpoints():
    identity = (0,)*7
    scalar = (1,0,0,0,0,0,0)
    pairing = (0,0,0,0,0,1,0)
    volume = (0,0,0,0,0,0,1)
    # Chiral and scalar terms, unequal raw moments, M near one.
    table = {k: {identity:Q(20+i,20),scalar:Q(1+i,61),pairing:Q(-1,71),volume:Q(1+i,93)}
             for i,k in enumerate(c.RAW)}
    t = tuple(map(Q,("1/3","-1/3","1/5","2/5","-1/7","1/4")))
    for signs in product((-1,1),repeat=3):
        vectors = ((t[0],0,0),(t[1],t[2],0),t[3:])
        d = tuple(1+sum(x*x for x in v) for v in vectors)
        xyz = [[2*x/di for x in v] for di,v in zip(d,vectors)]
        dot23 = sum(y*z for y,z in zip(xyz[1],xyz[2]))
        triple = xyz[0][0]*xyz[1][1]*xyz[2][2]
        a1 = signs[0]*(2-d[0])/d[0]
        val = {k: p[identity]+p[scalar]*a1+p[pairing]*dot23+p[volume]*triple for k,p in table.items()}
        for allocation in c.ALLOC.values():
            for idx,(target,threshold) in enumerate(zip(c.TARGETS,allocation)):
                endpoints = []
                for bits in product((-1,1),repeat=4):
                    if idx < 3:
                        name = ("U0","U","Z")[idx]
                        physical = (1+threshold)*(val["M"]+bits[0]*c.EPS)**2-val[name]-bits[1]*c.EPS
                    else:
                        u,v = ("U0","V0") if idx == 3 else ("U","V")
                        physical = (val[u]+bits[1]*c.EPS + val["Z"]+bits[2]*c.EPS
                                    - val[v]-bits[3]*c.EPS - (1-threshold)*(val["M"]+bits[0]*c.EPS)**2)
                    endpoints.append(physical)
                poly = c.lower_polynomial(table, signs, target, threshold)
                assert power_value(poly,t) == min(endpoints)*prod(d)**2
                assert c.upper_at(table,signs,t,target,threshold) == max(endpoints)


def check_bernstein():
    poly = {c.ZERO:Q(1,7), (3,1,0,0,0,0):Q(9,23), (0,0,0,0,1,1):Q(-2,3),
            (0,0,4,0,0,0):Q(5,11), (0,0,0,1,0,0):Q(4,13)}
    arr, scale = c.bernstein(poly)
    point = tuple(map(Q,("2/5","1/6","1","0","3/7","1/3")))
    for axis in range(6):
        for side, child in enumerate(c.bisect(arr,axis)):
            shifted = list(point)
            shifted[axis] = (shifted[axis]+side)/2
            actual = [lo+(1-lo)*x for lo,x in zip(c.LOW,shifted)]
            assert tensor_value(child,16*scale,point) == power_value(poly,actual)
    # Square of s-1/2: root has negative coefficients but two halves certify.
    square = {c.ZERO:Q(1,4), (1,0,0,0,0,0):-1, (2,0,0,0,0,0):1}
    b,k = c.bernstein(square)
    assert min(b)<0
    assert c.cover(b,k,None)==("0PP",0)
    assert c.cover(b,k,"0PP")==("0PP",0)
    assert c.cover(b,k,"?")==("?",None)
    for broken in ("P","0P","0PP?","x"):
        try:
            c.cover(b,k,broken)
        except ValueError:
            continue
        raise AssertionError(broken)


if __name__ == "__main__":
    check_endpoints()
    check_bernstein()
    print("Synthetic endpoint, chart, Bernstein, subdivision, and malformed replay controls passed.")
