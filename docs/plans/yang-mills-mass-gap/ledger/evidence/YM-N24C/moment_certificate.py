#!/usr/bin/env python3
"""Conservative rational moment certificates for YM-N24C.

Input is a JSON object with a nonempty 'steps' list. Each step has 'sectors',
a mapping from sector name to 'm' and 'h', each an order -> [lower,upper]
dictionary of nonnegative rational strings. 'vacuum' and 'excitation' are
[sector, ordered index] pairs; the allowed indices are 0 and 1. The full
physical space is 'full'. Moments must already enclose the actual operators.
The result records rational intervals without using floating-point logs.
"""
from fractions import Fraction
import json
import sys

ONE = Fraction(1)
ZERO = Fraction(0)


def outward(value, bits, upper=False):
    numerator = value.numerator << bits
    denominator = value.denominator
    scaled = -(-numerator // denominator) if upper else numerator // denominator
    return Fraction(scaled, 1 << bits)


def integer_root_floor(a, n):
    if a <= 1 or n == 1:
        return a
    # Binary search with power-of-two upper endpoint.
    lo = 0
    hi = 1 << ((a.bit_length() + n - 1) // n)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**n <= a:
            lo = mid
        else:
            hi = mid
    return hi if hi**n <= a else lo


def root(value, n, bits):
    """Directed dyadic enclosure of a nonnegative rational nth root."""
    if value < 0 or n <= 0:
        raise ValueError("invalid root")
    if value == 0:
        return ZERO, ZERO
    scaled_numerator = value.numerator << (bits*n)
    denominator = value.denominator
    k = integer_root_floor(scaled_numerator // denominator, n)
    lo = Fraction(k, 1 << bits)
    if k**n * denominator == scaled_numerator:
        return lo, lo
    return lo, Fraction(k+1, 1 << bits)


def power_two(k):
    return Fraction(1 << k) if k >= 0 else Fraction(1, 1 << (-k))


def log_series(t, bits):
    """log(t) for 1 <= t <= 2, using a positive convergent series."""
    if not 1 <= t <= 2:
        raise ValueError("log series argument out of range")
    y = (t-1)/(t+1)
    n = max(16, bits//3 + 8)
    power = y
    total = ZERO
    for k in range(n):
        total += 2*power/(2*k+1)
        power *= y*y
    tail = 2*power/((2*n+1)*(1-y*y))
    return total, total+tail


def log_bounds(value, bits):
    if value <= 0:
        raise ValueError("nonpositive log argument")
    k = value.numerator.bit_length() - value.denominator.bit_length()
    t = value/power_two(k)
    if t < 1:
        k -= 1
        t *= 2
    if not 1 <= t < 2:
        raise AssertionError("binary range reduction")
    lo, hi = log_series(t,bits)
    l2, u2 = log_series(Fraction(2),bits)
    if k >= 0:
        lo, hi = lo+k*l2, hi+k*u2
    else:
        lo, hi = lo+k*u2, hi+k*l2
    return outward(lo,bits), outward(hi,bits,True)


def log_interval(x, bits):
    return log_bounds(x[0],bits)[0], log_bounds(x[1],bits)[1]


def add(a,b):
    return a[0]+b[0], a[1]+b[1]


def scale(a,c):
    return (c*a[0],c*a[1]) if c >= 0 else (c*a[1],c*a[0])


def parse_moments(raw):
    result = {}
    for key, values in raw.items():
        order = int(key)
        if order <= 0 or order in result or len(values) != 2:
            raise ValueError("bad moment order or interval")
        if any(not isinstance(value,(str,int)) or isinstance(value,bool) for value in values):
            raise ValueError("moment endpoints must be rational strings or integers")
        lo, hi = map(Fraction,values)
        if not 0 <= lo <= hi:
            raise ValueError("bad moment enclosure")
        result[order] = lo,hi
    return result


def exterior(m):
    """Exterior-square moment intervals, derived from ordinary moments."""
    result = {}
    for k, (l,u) in m.items():
        if 2*k not in m:
            continue
        l2,u2 = m[2*k]
        lo,hi = max(ZERO,(l*l-u2)/2),(u*u-l2)/2
        if hi < lo:
            raise ValueError("inconsistent exterior moment enclosure")
        result[k] = lo,hi
    return result


def largest(m,bits):
    """Leading singular-value interval from moments of squared values."""
    if not m:
        return ZERO,None
    uppers = [root(hi,2*k,bits)[1] for k,(_,hi) in m.items()]
    lowers = [ZERO]
    for k,(_,hi) in m.items():
        if hi > 0 and k+1 in m:
            lowers.append(root(m[k+1][0]/hi,2,bits)[0])
        elif hi == 0 and any(l>0 for l,_ in m.values()):
            raise ValueError("inconsistent zero moment enclosure")
    lo,up = max(lowers),min(uppers)
    if lo > up:
        raise ValueError("inconsistent leading interval")
    return lo,up


def ordered(m,index,bits):
    lo,hi = largest(m,bits)
    if index == 0:
        return lo,hi
    if index != 1:
        raise ValueError("ordered index must be 0 or 1")
    pl,pu = largest(exterior(m),bits)
    lower = pl/hi if hi is not None and hi>0 else ZERO
    upper = pu/lo if pu is not None and lo>0 else hi
    if hi is not None and upper is not None:
        upper = min(upper,hi)
    if upper is not None and lower>upper:
        raise ValueError("inconsistent second singular interval")
    return lower,upper


def error_upper(h,bits):
    if not h:
        return None
    return min(root(upper,2*k,bits)[1] for k,(_,upper) in h.items())


def relative(s,index,bits):
    lower,upper = ordered(s["m"],index,bits)
    d = error_upper(s["h"],bits)
    eta = d/lower if d is not None and lower>0 else None
    return dict(bounds=(lower,upper),d=d,eta=eta)


def gap_bounds(steps,vacuum,excitation,bits):
    errors = (ZERO,ZERO)
    records = []
    usable = True
    v=e=None
    for j,sectors in enumerate(steps):
        v=relative(sectors[vacuum[0]],vacuum[1],bits)
        e=relative(sectors[excitation[0]],excitation[1],bits)
        a,b=v["eta"],e["eta"]
        record=dict(step=j,vacuum=v,excitation=e,correction=None)
        if a is not None and b is not None and a<1 and b<1:
            lo=log_bounds((1-a)/(1+b),bits)[0]/(1<<j)
            hi=log_bounds((1+a)/(1-b),bits)[1]/(1<<j)
            record["correction"]=(lo,hi)
            errors=add(errors,(lo,hi))
        else:
            usable=False
        records.append(record)
    vl,vu=v["bounds"]
    el,eu=e["bounds"]
    if vl>0 and el>0 and vu is not None and eu is not None:
        # A_J = B_{J-1}* B_{J-1}.  Divide the doubled logarithm by 2^J.
        terminal = (
            log_bounds(vl/eu,bits)[0]/(1<<(len(steps)-1)),
            log_bounds(vu/el,bits)[1]/(1<<(len(steps)-1)),
        )
    else:
        terminal=None
    if not usable or terminal is None:
        return dict(resolved=False,terminal=terminal,total=None,steps=records)
    total=add(terminal,errors)
    return dict(resolved=True,terminal=terminal,total=total,steps=records)


def trace_step(sector,p,bits):
    k=p//2
    m=sector["m"].get(k)
    h=sector["h"].get(k)
    if m is None or h is None or m[0]<=0:
        return None,None
    eps=root(h[1]/m[0],p,bits)[1]
    if eps>=1:
        return eps,None
    correction=scale((log_bounds(1-eps,bits)[0],log_bounds(1+eps,bits)[1]),p)
    return eps,correction


def trace_bounds(steps,bits):
    """Scale-independent purity and normalized thermal trace error."""
    corrections=(ZERO,ZERO)
    trace_distance=ZERO
    rows=[]
    purity_valid=True
    thermal_valid=True
    for j,sectors in enumerate(steps):
        p=1 << (len(steps)-j)
        eps,c=trace_step(sectors["full"],p,bits)
        eps2,c2=trace_step(sectors["full"],2*p,bits)
        correction=None
        if c is not None and c2 is not None:
            correction=add(scale(c,2),scale(c2,-1))
            corrections=add(corrections,correction)
        else:
            purity_valid=False
        rows.append(dict(step=j,p=p,epsilon=eps,epsilon2=eps2,correction=correction))
        if eps is None or eps>=1:
            thermal_valid=False
        if thermal_valid and trace_distance<2:
            trace_distance=min(Fraction(2),
                trace_distance+p*(2+eps)*eps*(1+eps)**(p-2))
    last=steps[-1]["full"]["m"]
    terminal=None
    if 1 in last and 2 in last and last[1][0]>0 and last[2][0]>0:
        terminal=add(scale(log_interval(last[1],bits),2),
                     scale(log_interval(last[2],bits),-1))
    total=add(terminal,corrections) if purity_valid and terminal is not None else None
    if total is not None:
        total=(max(ZERO,total[0]),total[1])
        if total[1]<total[0]:
            raise ValueError("purity enclosure incompatible with positivity")
    return dict(purity=total,purity_terminal=terminal,
                trace_distance=trace_distance if thermal_valid else None,
                steps=rows)


def certificate(doc):
    bits=int(doc.get("bits",128))
    if bits<16:
        raise ValueError("at least 16 fractional precision bits required")
    steps=[]
    for step in doc["steps"]:
        steps.append({name:{k:parse_moments(sector.get(k,{})) for k in ("m","h")}
                      for name,sector in step["sectors"].items()})
    if not steps:
        raise ValueError("empty recursion")
    result=gap_bounds(steps,doc["vacuum"],doc["excitation"],bits)
    return dict(gap=result,thermal=trace_bounds(steps,bits))


def encode(value):
    if isinstance(value,Fraction):
        return str(value)
    raise TypeError(type(value))


if __name__=="__main__":
    with open(sys.argv[1]) as handle:
        result=certificate(json.load(handle))
    print(json.dumps(result,default=encode,indent=2))
