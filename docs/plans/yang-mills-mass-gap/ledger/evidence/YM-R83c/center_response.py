"""Certified relative responses to the second and third temporal center sheets."""
from collections import Counter
from decimal import Decimal,localcontext
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import isqrt

S=10**41
ZERO=(0,0)
ONE=(S,S)
K=8


def up(a,b):
    return -((-a)//b)
def rat(a,b=1):
    return a*S//b,up(a*S,b)
def add(x,y):
    return x[0]+y[0],x[1]+y[1]
def sub(x,y):
    return x[0]-y[1],x[1]-y[0]
def neg(x):
    return -x[1],-x[0]
def scale(x,n):
    assert n>=0
    return n*x[0],n*x[1]
def div_int(x,n):
    return x[0]//n,up(x[1],n)
def mul(x,y):
    assert x[0]>=0 and y[0]>=0
    return x[0]*y[0]//S,up(x[1]*y[1],S)
def inv(x):
    assert x[0]>0
    return S*S//x[1],up(S*S,x[0])
def root(x):
    a=isqrt(x[0]*S); b=isqrt(x[1]*S)
    return a,b+(b*b!=x[1]*S)
def power(x,n):
    a=ONE
    while n:
        if n&1: a=mul(a,x)
        n//=2
        if n: x=mul(x,x)
    return a
def exp_i(x):
    with localcontext() as c:
        c.prec=80
        v=[(Decimal(n)/Decimal(S)).exp() for n in x]
        l,d=v[0].next_minus().as_integer_ratio()
        h,e=v[1].next_plus().as_integer_ratio()
        return l*S//d,up(h*S,e)

def arctan(n):
    v=[Fraction((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(40)]
    return sum(v),sum(v[:-1])
a,b=arctan(5);c,d=arctan(239)
pi_lower=16*a-4*d;pi_upper=16*b-4*c
PI=(rat(pi_lower.numerator,pi_lower.denominator)[0],rat(pi_upper.numerator,pi_upper.denominator)[1])


@lru_cache(None)
def sine_sq(v,period):
    x=div_int(scale(PI,v),2*period)
    xx=mul(x,x); term=x; total=ZERO
    for j in range(34):
        total=add(total,term) if j%2==0 else sub(total,term)
        term=div_int(mul(term,xx),(2*j+2)*(2*j+3))
        if term[1] <=2: break
    total=(max(0,total[0]-term[1]),min(S,total[1]+term[1]))
    return mul(total,total)


def cost(q):
    """2 log((1+q)/(1-q)), using the positive atanh expansion."""
    assert q[1]<S//3
    qq=mul(q,q)
    term=q; total=ZERO
    for i in range(80):
        total=add(total,div_int(term,2*i+1))
        term=mul(term,qq)
        if term[1]<=2:
            tail=div_int(mul(term,inv(sub(ONE,qq))),2*i+3)
            return scale((total[0],total[1]+tail[1]),4)
    raise ValueError('series did not converge')


def continuum_tail(period_factor):
    # Let j=max |k_i|>K for integer lattice momenta k. For the adjacent
    # twist ratios q <= exp(pi)*exp(-2*pi*j) < 24/500^j. For the
    # magnetic H at period L/2 q < 5/23^j. There are 24j^2+2 such points.
    x=Fraction(1,500 if period_factor==1 else 23)
    pref=24 if period_factor==1 else 5
    first=K+1
    tail=x**first*((24*first**2+2)/(1-x)+48*first*x/(1-x)**2+24*x*(1+x)/(1-x)**3)
    bound=5*pref*tail
    return rat(bound.numerator,bound.denominator)[1]


def total_cost(L,count,period_factor):
    bits=(1,)*count+(0,)*(3-count)
    labels=Counter()
    places=range(L) if L else range(-K,K+1)
    for p in product(places,repeat=3):
        if L:
            label=tuple(sorted(min(2*j+b,2*L-2*j-b) for j,b in zip(p,bits)))
        else:
            label=sum((2*j+b)**2 for j,b in zip(p,bits))
        labels[label]+=1
    total=ZERO
    for label,mult in labels.items():
        if L:
            h=ZERO
            for v in label: h=add(h,sine_sq(v,L))
            base=add(root(h),root(add(ONE,h)))
            q=power(inv(mul(base,base)),L//period_factor)
        else:
            q=exp_i(neg(div_int(mul(PI,root(rat(label))),period_factor)))
        total=add(total,scale(cost(q),mult))
    if not L:
        total=(total[0],total[1]+continuum_tail(period_factor))
    return total


def bounds(v,places=12):
    factor=10**(41-places)
    lo=v[0]//factor;hi=up(v[1],factor)
    def fmt(n):
        a,b=divmod(abs(n),10**places)
        return ('-' if n<0 else '')+f'{a}.{b:0{places}d}'
    return '['+fmt(lo)+', '+fmt(hi)+']'


def log_two():
    # 2 atanh(1/3)=log 2 via a direct rational series.
    q=Fraction(1,3)
    lo=sum(2*q**(2*j+1)/(2*j+1) for j in range(56))
    hi=lo+2*q**113/(113*(1-q*q))
    return rat(lo.numerator,lo.denominator)[0],rat(hi.numerator,hi.denominator)[1]


if __name__=='__main__':
    assert exp_i(PI)[1] < 24*S and exp_i(scale(PI,2))[0] > 500*S and exp_i(PI)[0]>23*S
    for L in (4,8,16,32,64,0):
        c1,c2=[total_cost(L,s,1) for s in (1,2)]
        r1,r2=exp_i(neg(c1)),exp_i(neg(c2))
        assert 0<r1[0]<r1[1]<r2[0]<r2[1]<S
        # The magnetic spatial x-y twist has two one-axis adjoint signs
        # and one two-axis sign; the time period is L/2.
        mag=add(log_two(),add(scale(total_cost(L,1,2),2),total_cost(L,2,2)))
        print('L',L,'r2/r1',bounds(r1),'r3/r2',bounds(r2),'r3/r1',bounds(mul(r1,r2)),'H_magnetic',bounds(mag),flush=True)
