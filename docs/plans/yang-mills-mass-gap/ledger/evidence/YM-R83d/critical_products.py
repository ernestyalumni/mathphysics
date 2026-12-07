"""Certified critical amplitudes on the original periodic seed aspect."""
from collections import Counter
from decimal import Decimal,localcontext
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'YM-R83c'))
import center_response as flux
from center_response import S,ONE,ZERO,PI,add,sub,scale,div_int,mul,inv,root,power,neg,exp_i,rat,bounds,log_two


def log_i(x):
    with localcontext() as c:
        c.prec=80
        a,b=[(Decimal(n)/Decimal(S)).ln() for n in x]
        al,ad=a.next_minus().as_integer_ratio(); bh,bd=b.next_plus().as_integer_ratio()
        return al*S//ad,flux.up(bh*S,bd)


def nozero(L,period_factor):
    # Positive log of the reciprocal of Phi; all momenta here are periodic.
    labels=Counter()
    grid=range(L) if L else range(-flux.K,flux.K+1)
    for p in product(grid,repeat=3):
        if not any(p): continue
        if L:
            key=tuple(sorted(2*min(x,L-x) for x in p))
        else:
            key=4*sum(k*k for k in p)
        labels[key]+=1
    val=ZERO
    for key,n in labels.items():
        if L:
            w=ZERO
            for k in key: w=add(w,flux.sine_sq(k,L))
            b=add(root(w),root(add(ONE,w)))
            q=power(inv(mul(b,b)),L//period_factor)
        else:
            q=exp_i(neg(div_int(mul(PI,root(rat(key))),period_factor)))
        val=add(val,scale(flux.cost(q),n))
    if not L: val=(val[0],val[1]+flux.continuum_tail(period_factor))
    return val


def evaluate(L):
    m,doubled=nozero(L,2),nozero(L,1)
    h=add(div_int(sub(scale(log_two(),9),log_i(PI)),2),scale(m,3))
    first=mul(div_int(root(PI),8),exp_i(neg(add(scale(m,2),doubled))))
    second=mul(first,exp_i(neg(flux.total_cost(L,1,1))))
    third=mul(second,exp_i(neg(flux.total_cost(L,2,1))))
    return h,first,second,third


if __name__=='__main__':
    flux.K=12
    for L in (4,8,16,32,64,0):
        h,a,b,c=evaluate(L)
        print('L',L,'H offset',bounds(h),'r1 amplitude',bounds(a),'r2',bounds(b),'r3',bounds(c),flush=True)
