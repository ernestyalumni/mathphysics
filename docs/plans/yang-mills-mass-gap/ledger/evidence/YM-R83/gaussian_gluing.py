"""Enclose the complete global-color singlet trace of the open spatial Wilson limit."""
import argparse
from collections import Counter
from decimal import Decimal, localcontext, ROUND_CEILING, ROUND_FLOOR
from functools import lru_cache
from itertools import product
from math import isqrt
import json

DIGITS = 55
SCALE = 10 ** DIGITS
ORDER = 160
MODE_CUTOFF = 26


def up(a, b):
    return -((-a) // b)


class Interval:
    """Endpoints are integer multiples of 10^-55. All arithmetic rounds out."""
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    @classmethod
    def rational(cls, a, b=1):
        return cls(a*SCALE//b, up(a*SCALE, b))

    def __add__(self, other):
        return Interval(self.lo+other.lo, self.hi+other.hi)

    def __sub__(self, other):
        return Interval(self.lo-other.hi, self.hi-other.lo)

    def __mul__(self, other):
        ps = (self.lo*other.lo, self.lo*other.hi, self.hi*other.lo, self.hi*other.hi)
        return Interval(min(ps)//SCALE, up(max(ps), SCALE))

    def times(self, n):
        assert n >= 0
        return Interval(n*self.lo, n*self.hi)

    def over(self, n):
        assert n > 0
        return Interval(self.lo//n, up(self.hi, n))

    def __truediv__(self, other):
        assert other.lo > 0
        return self * Interval(SCALE*SCALE//other.hi, up(SCALE*SCALE, other.lo))

    def square(self):
        low = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return Interval(low//SCALE, up(max(self.lo**2, self.hi**2), SCALE))

    def sqrt(self):
        assert self.lo >= 0
        low, high = isqrt(self.lo*SCALE), isqrt(self.hi*SCALE)
        return Interval(low, high + (high*high != self.hi*SCALE))

    def power(self, n):
        assert n >= 0
        a, b = ONE, self
        while n:
            if n % 2:
                a = a*b
            n //= 2
            if n:
                b = b.square()
        return a

    def transcend(self, function):
        # Decimal.exp and Decimal.ln are correctly rounded to nearest. Widen one
        # decimal neighbor before exact rescaling and outward integer rounding.
        with localcontext() as ctx:
            ctx.prec = 100
            inputs = [Decimal(v).scaleb(-DIGITS) for v in (self.lo,self.hi)]
            low, high = [getattr(v,function)() for v in inputs]
            def endpoint(v, rounding):
                n, exponent = v.as_integer_ratio()
                return (n*SCALE)//exponent if rounding==ROUND_FLOOR else up(n*SCALE,exponent)
            low_bound = 0 if function == 'ln' and inputs[0] == 1 else endpoint(low.next_minus(), ROUND_FLOOR)
            high_bound = 0 if function == 'ln' and inputs[1] == 1 else endpoint(high.next_plus(), ROUND_CEILING)
            return Interval(low_bound,high_bound)

    def output(self):
        def fmt(v):
            sign = '-' if v < 0 else ''
            a,b=divmod(abs(v),SCALE)
            return f'{sign}{a}.{b:0{DIGITS}d}'
        return [fmt(self.lo),fmt(self.hi)]


ZERO = Interval.rational(0)
ONE = Interval.rational(1)


def atan_inv(n):
    multiplier = Interval.rational(1,n)
    x, series = multiplier, ZERO
    for i in range(100):
        y = x.over(2*i+1)
        series = series+y if i%2 == 0 else series-y
        x = x * multiplier.square()
        if x.hi <= 2:
            return Interval(series.lo-x.hi,series.hi+x.hi)
    raise ValueError('arctangent did not converge')


PI = atan_inv(5).times(16)-atan_inv(239).times(4)


@lru_cache(None)
def sin_half_interval(k, extent):
    x = PI.times(k).over(2*(extent+1))
    y, total = x, ZERO
    for j in range(50):
        total = total+y if j%2 == 0 else total-y
        y = (y*x.square()).over((2*j+2)*(2*j+3))
        if y.hi <= 2:
            return Interval(max(0,total.lo-y.hi), min(SCALE,total.hi+y.hi))
    raise ValueError('sine did not converge')


def mode_weights(sides, length, cutoff):
    """Returns (q,multiplicity) with q at period L, or the limiting period."""
    counts = Counter()
    extents = [a*length if length else cutoff for a in sides]
    for ks in product(*(range(w+1) for w in extents)):
        multiplicity = sum(k>0 for k in ks)-1
        if multiplicity < 1:
            continue
        if length:
            # Sorting treats repeated dispersion labels identically.
            key = tuple(sorted((k,w) for k,w in zip(ks,extents) if k))
        else:
            key = sum((2*k//a)**2 for k,a in zip(ks,sides))
        counts[key] += multiplicity
    values=[]
    for key,multiplicity in counts.items():
        if length:
            sine_sum=ZERO
            for k,w in key:
                sine_sum=sine_sum+sin_half_interval(k,w).square()
            # exp(-omega) = 1/(sqrt(1+sine_sum)+sqrt(sine_sum))^2.
            r = ONE/((ONE+sine_sum).sqrt()+sine_sum.sqrt()).square()
            q = r.power(length)
        else:
            q = (ZERO-(PI*Interval.rational(key).sqrt()).over(2)).transcend('exp')
        values.append((q,multiplicity))
    return values


def spatial_tail(cutoff,h):
    # In the continuum h*omega >= pi*h*max(k)/2. At max k=j
    # there are at most 3(j+1)^2 labels, each with multiplicity <=2.
    x = (ZERO-PI.times(h).over(2)).transcend('exp')
    j = cutoff+1
    inv = ONE/(ONE-x)
    series = inv.times((j+1)**2) + (x*inv.square()).times(2*(j+1)) + x*(ONE+x)*inv.power(3)
    sum_q = (x.power(j)*series).times(6)
    return sum_q.times(3)/(ONE-x.power(j))


def projected(weights,h,continuum_tail=ZERO):
    sums_lo, sums_hi = [0]*(ORDER+1),[0]*(ORDER+1)
    maxq=0
    count=0
    # When a power is below two grid units, all later powers are at most
    # two units. A difference array adds this uniform error in one operation.
    remainder=[0]*(ORDER+2)
    for w,mul in weights:
        w=w.power(h)
        maxq=max(maxq,w.hi)
        count+=mul
        l,u=w.lo,w.hi
        for k in range(1,ORDER+1):
            if u<=2:
                remainder[k]+=mul*u
                break
            sums_lo[k]+=mul*l
            sums_hi[k]+=mul*u
            l=l*w.lo//SCALE
            u=up(u*w.hi,SCALE)
    acc=0
    sums=[]
    for k in range(ORDER+1):
        acc+=remainder[k]
        sums.append(Interval(sums_lo[k],sums_hi[k]+acc))
    a=[ONE]
    for j in range(1,ORDER+1):
        total=ZERO
        for k in range(1,j+1):
            total=total+sums[k]*a[j-k]
        a.append(total.over(j))
    logs=ZERO
    for k in range(1,ORDER+1):
        logs=logs+sums[k].over(k)
    qmax=Interval(0,maxq)
    rem=(sums[1]*qmax.power(ORDER)).over(ORDER+1)/(ONE-qmax)
    logs=Interval(logs.lo,logs.hi+rem.hi)
    positive=ONE
    for j in range(ORDER):
        positive=positive+(a[j]-a[j+1]).square()
    # a_j <= A(2)/2^j, with log A(2) <= 2p1/(1-2qmax).
    bound=(sums[1].times(2)/(ONE-qmax.times(2))).times(2).transcend('exp')
    # sum_{j>=ORDER}(2^-j+2^-(j+1))^2 = 3*4^-ORDER
    tail=bound.times(3).over(4**ORDER)
    positive=Interval(positive.lo,positive.hi+tail.hi).over(2)
    logz=logs+positive.transcend('ln')
    return Interval(logz.lo,logz.hi+continuum_tail.hi), count


def run(length,shape):
    sides=tuple(map(int,shape))
    values=mode_weights(sides,length,MODE_CUTOFF)
    lz={}
    for h in (1,2,4):
        lz[h],count=projected(values,h,spatial_tail(MODE_CUTOFF,h) if not length else ZERO)
    costs={h:(lz[h].times(2)-lz[2*h]).output() for h in (1,2)}
    return dict(L=length,shape=shape,H=costs,oscillators=count,logZ={h:v.output() for h,v in lz.items()})


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('length',type=int,help='0 requests the infinite-size ordered limit')
    ap.add_argument('shape',choices=['11','21','22','111','211','221','222'])
    args=ap.parse_args()
    print(json.dumps(run(args.length,args.shape),sort_keys=True),flush=True)
