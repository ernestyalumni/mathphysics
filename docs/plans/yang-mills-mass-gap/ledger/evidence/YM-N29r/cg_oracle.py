#!/usr/bin/env python3
"""Normalized magnetic basis oracle for N29, independent of polynomial coordinates."""
from functools import lru_cache
from itertools import product
from math import sqrt
from collections import defaultdict
import json
from sympy import Rational
from sympy.physics.wigner import clebsch_gordan


@lru_cache(maxsize=None)
def cg(a, ka, b, kb, c, kc):
    if not (0 <= ka <= a and 0 <= kb <= b and 0 <= kc <= c):
        return 0.0
    ja, jb, jc = (Rational(n,2) for n in (a,b,c))
    ma, mb, mc = ja-ka, jb-kb, jc-kc
    if ma+mb != mc:
        return 0.0
    return float(clebsch_gordan(ja,jb,jc,ma,mb,mc).evalf(30))


def dot(v,w):
    return sum(value*w.get(key,0.0) for key,value in v.items())


@lru_cache(maxsize=None)
def inv(labels):
    a,b,c,d=labels
    qset=sorted(set(range(abs(a-b),a+b+1,2))
                &set(range(abs(c-d),c+d+1,2)))
    basis=[]
    if sum(labels)%2:
        assert not qset
        return ()
    total=sum(labels)//2
    tuples=[k for k in product(*(range(n+1) for n in labels))
            if sum(k)==total]
    for q in qset:
        v={}
        for k0,k1,k2,k3 in tuples:
            twice_m=a+b-2*(k0+k1)
            if abs(twice_m)>q or (q-twice_m)%2:
                continue
            j=(q-twice_m)//2
            coefficient=cg(a,k0,b,k1,q,j)*cg(c,k2,d,k3,q,q-j)
            if coefficient:
                v[k0,k1,k2,k3]=coefficient*(-1)**j/sqrt(q+1)
        basis.append(v)
    for i,v in enumerate(basis):
        for j,w in enumerate(basis):
            assert abs(dot(v,w)-(i==j))<=1e-12, (labels,i,j)
    return tuple(basis)


def marked(labels,outputs):
    input_basis=inv(labels)
    output_basis=inv(outputs)
    hs=0.0
    complement=0.0
    for vector in input_basis:
        result=defaultdict(float)
        for (k0,k1,k2,k3),coefficient in vector.items():
            for a,b,phase in ((0,1,1),(1,0,-1)):
                e0=outputs[0]-labels[0]+2*k0-1+2*a
                e1=outputs[1]-labels[1]+2*k1-1+2*b
                assert e0%2==e1%2==0
                r0,r1=e0//2,e1//2
                amplitude=(coefficient*phase*
                           cg(labels[0],k0,1,a,outputs[0],r0)*
                           cg(labels[1],k1,1,b,outputs[1],r1))
                if amplitude:
                    result[r0,r1,k2,k3]+=amplitude
        norm=dot(result,result)
        proj=sum(dot(result,w)**2 for w in output_basis)
        error=abs(norm-proj)
        assert error<=1e-12*max(1,norm),(labels,outputs,norm,proj)
        complement=max(complement,error)
        hs+=norm
    return hs,complement


def main():
    count=0
    for labels in product(range(4),repeat=4):
        for a,b in product((labels[0]-1,labels[0]+1),
                           (labels[1]-1,labels[1]+1)):
            if min(a,b)<0:
                continue
            outputs=(a,b,labels[2],labels[3])
            value,error=marked(labels,outputs)
            if labels==(0,0,0,0) and outputs==(1,1,0,0):
                assert abs(value-2)<1e-12
            print(json.dumps(dict(labels=labels,outputs=outputs,
                                  hs=value,complement=error)),flush=True)
            count+=1
    assert count==784


if __name__=="__main__":
    main()
