#!/usr/bin/env python3
"""Directed exterior-relative gap certificate for YM-N24C3.

The input format is the moment_certificate.py step schema with 'full' and
'exterior' sector entries. The latter contains moments on the global
antisymmetric double-copy space, including the exterior residual. Optional
'vacuum_sector' and 'exterior_sector' keys select different sector names.
"""
from fractions import Fraction
import json
import sys
from moment_certificate import (ZERO, root, power_two, parse_moments, log_bounds,
                                add, encode)

def root_relative(value,n,bits):
    if value<0 or n<=0:
        raise ValueError("invalid root")
    if not value:
        return ZERO,ZERO
    e=value.numerator.bit_length()-value.denominator.bit_length()
    if value<power_two(e):
        e-=1
    q=e//n
    t=value/power_two(n*q)
    if not 1<=t<power_two(n):
        raise AssertionError("root range reduction")
    lo,hi=root(t,n,bits)
    s=power_two(q)
    return s*lo,s*hi

def relative_top(sector,bits):
    m=parse_moments(sector["m"])
    h=parse_moments(sector["h"])
    upper=min((root_relative(hi,2*k,bits)[1] for k,(_,hi) in m.items()),default=None)
    lower=max((root_relative(m[k+1][0]/hi,2,bits)[0] for k,(_,hi) in m.items()
               if k+1 in m and hi>0),default=ZERO)
    if upper is not None and upper<lower:
        raise ValueError("inconsistent leading moment intervals")
    d=min((root_relative(hi,2*k,bits)[1] for k,(_,hi) in h.items()),default=None)
    eta=d/lower if d is not None and lower>0 else None
    return dict(bounds=(lower,upper),error=d,eta=eta)

def certificate(doc):
    steps=doc["steps"]
    if not steps:
        raise ValueError("empty recursion")
    bits=int(doc.get("bits",128))
    if bits<16:
        raise ValueError("at least 16 fractional precision bits required")
    vn=doc.get("vacuum_sector","full")
    xn=doc.get("exterior_sector","exterior")
    total=(ZERO,ZERO)
    usable=True
    records=[]
    for j,step in enumerate(steps):
        v=relative_top(step["sectors"][vn],bits)
        x=relative_top(step["sectors"][xn],bits)
        a,b=v["eta"],x["eta"]
        correction=None
        if a is not None and b is not None and a<1 and b<1:
            correction=(log_bounds((1-a)**2/(1+b),bits)[0]/(1<<j),
                        log_bounds((1+a)**2/(1-b),bits)[1]/(1<<j))
            total=add(total,correction)
        else:
            usable=False
        records.append(dict(step=j,vacuum=v,exterior=x,correction=correction))
    vl,vu=v["bounds"]
    xl,xu=x["bounds"]
    terminal=None
    if vl>0 and xl>0 and vu is not None and xu is not None:
        terminal=(log_bounds(vl**2/xu,bits)[0]/(1<<(len(steps)-1)),
                  log_bounds(vu**2/xl,bits)[1]/(1<<(len(steps)-1)))
    if not usable or terminal is None:
        result=None
    else:
        result=add(terminal,total)
    return dict(resolved=result is not None,total=result,terminal=terminal,steps=records)

if __name__=="__main__":
    with open(sys.argv[1]) as handle:
        doc=json.load(handle)
    print(json.dumps(certificate(doc),default=encode,indent=2))
