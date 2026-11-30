"""Exact transfer-matrix check of a two-slice law for finite periodic Z2 gauge theory."""
import argparse
from collections import Counter
from decimal import Decimal, localcontext, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from functools import reduce
from itertools import product
from math import gcd
from pathlib import Path

import numpy as np


def spatial_orbits(sides):
    """Choose tree gauge; keep self-links and repeated plaquette edges."""
    sites = tuple(product(*(range(length) for length in sides)))
    index = {x:i for i,x in enumerate(sites)}
    edges = 3*len(sites)
    def step(x, axis):
        y = list(x)
        y[axis] = (y[axis]+1) % sides[axis]
        return tuple(y)
    def mask(x, axis):
        return 1 << (3*index[x]+axis)
    tree = 0
    for x in sites[1:]:
        axis = next(i for i in range(3) if x[i])
        parent = list(x)
        parent[axis] -= 1
        tree |= mask(tuple(parent), axis)
    free = [i for i in range(edges) if not tree>>i & 1]
    states = [sum(((s>>j)&1)<<i for j,i in enumerate(free)) for s in range(1<<len(free))]
    gauge = []
    for s in range(1<<(len(sites)-1)):
        signs = s<<1
        gauge.append(sum(mask(x,i) for x in sites for i in range(3)
                         if ((signs>>index[x]) ^ (signs>>index[step(x,i)])) & 1))
    assert len(set(gauge))==len(gauge) and len(gauge)*len(states)==1<<edges
    faces = [mask(x,i)^mask(step(x,i),j)^mask(step(x,j),i)^mask(x,j)
             for x in sites for i in range(3) for j in range(i+1,3)]
    return states,gauge,faces,edges


def transfer(sides,a,b):
    states,gauge,faces,edges = spatial_orbits(sides)
    kinetic = [sum(a**(2*h)*b**(2*(edges-h))
                   for g in gauge for h in [(s^g).bit_count()]) for s in states]
    spatial = [sum((s&face).bit_count()%2 for face in faces) for s in states]
    diagonal = [a**f*b**(len(faces)-f) for f in spatial]
    nums = np.array([[diagonal[i]*diagonal[j]*kinetic[i^j] for j in range(len(states))]
                     for i in range(len(states))],dtype=object)
    scale = (1<<edges)*b**(2*(edges+len(faces)))
    common = reduce(gcd,nums.flat,scale)
    return nums//common,scale//common


def log_edges(value,ctx):
    """Decimal.ln is correctly rounded to nearest. Its adjacent values enclose it."""
    approx = ctx.ln(Decimal(value))
    return ctx.next_minus(approx),ctx.next_plus(approx)


def cost_interval(z,z2):
    with localcontext() as ctx:
        ctx.prec=45
        lz,hz=log_edges(z,ctx)
        l2,h2=log_edges(z2,ctx)
        ctx.rounding=ROUND_FLOOR
        low=2*lz-h2
        ctx.rounding=ROUND_CEILING
        return low,2*hz-l2


def entropy_sum(counts,ctx):
    low=high=Decimal(0)
    for value,count in counts.items():
        x,y=log_edges(value,ctx)
        mult=Decimal(value*count)
        ctx.rounding=ROUND_FLOOR
        low+=mult*x
        ctx.rounding=ROUND_CEILING
        high+=mult*y
    return low,high


def information_interval(weights,z):
    row_weights=Counter(weights.sum(axis=1))
    with localcontext() as ctx:
        ctx.prec=45
        low,high=entropy_sum(Counter(weights.flat),ctx)
        rl,rh=entropy_sum(row_weights,ctx)
        lz,hz=log_edges(z,ctx)
        # Use the adverse endpoint of each positive coefficient before subtraction.
        ctx.rounding=ROUND_CEILING
        subtract_hi=2*rh
        ctx.rounding=ROUND_FLOOR
        subtract_lo=2*rl
        lower=(low-subtract_hi)/Decimal(z)+lz
        ctx.rounding=ROUND_CEILING
        return lower,(high-subtract_lo)/Decimal(z)+hz


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('shape',choices=['211','221'])
    parser.add_argument('a',type=int)
    parser.add_argument('b',type=int)
    parser.add_argument('n',type=int)
    parser.add_argument('--histogram',type=Path)
    args=parser.parse_args()
    sides=tuple(map(int,args.shape))
    assert args.n>=2 and args.n%2==0 and 0<args.a<=args.b
    m,scale=transfer(sides,args.a,args.b)
    # Divide numerator and denominator together at construction only.
    half=np.linalg.matrix_power(m,args.n//2)
    squared=half*half
    z=int(squared.sum())
    twice=half@half
    z2=int((twice*twice).sum())
    purity=Fraction(z2,z*z)
    assert 0<purity<=1
    if args.histogram:
        assert sides==(2,2,1) and args.n==2
        lines=args.histogram.read_text().splitlines()
        assert lines[0].startswith('# sides 1,2,2,2 ') and ' twist [] ' in lines[0]
        histogram=[tuple(map(int,line.split())) for line in lines if not line.startswith('#')]
        ratio=Fraction(args.a,args.b)**2
        exact=sum(count*ratio**w for w,count in histogram)/sum(count for w,count in histogram)
        assert Fraction(z,scale**args.n)==exact
    cost=cost_interval(z,z2)
    info=information_interval(squared,z)
    if args.a==args.b:
        assert purity==1 and info[0]<=0<=info[1] and cost[0]<=0<=cost[1]
    else:
        with localcontext() as ctx:
            ctx.prec=45
            ctx.rounding=ROUND_FLOOR
            assert cost[1]<=2*info[0]
    print(f'space={sides}, n={args.n}, a/b={args.a}/{args.b}, orbit states={len(m)}')
    print(f'purity = {purity}')
    print(f'cost in [{cost[0]}, {cost[1]}]')
    print(f'information in [{info[0]}, {info[1]}]')
    if args.histogram:print('Normalized partition function matches independent weight enumerator.')


if __name__=='__main__':
    main()
