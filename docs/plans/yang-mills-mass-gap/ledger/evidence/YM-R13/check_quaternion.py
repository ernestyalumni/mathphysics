"""A nonabelian finite-subgroup check, with exact normalized partition functions."""
import argparse
from decimal import ROUND_FLOOR, localcontext
from fractions import Fraction
from functools import lru_cache, reduce
from itertools import combinations, product
from math import gcd
from pathlib import Path
import importlib.util

import numpy as np

spec = importlib.util.spec_from_file_location('z2_control', Path(__file__).with_name('check_z2_information.py'))
z2 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(z2)

# Low two bits label 1,i,j,k and bit 2 denotes the central minus sign.
def mul(x,y):
    i,j=x%4,y%4
    negative = (i==j and i!=0) or (i,j) in ((2,1),(3,2),(1,3))
    return (i^j) | ((x^y^(4 if negative else 0)) & 4)


def inverse(x):
    return x^4 if x%4 else x


def energy(x):
    # 1 - Re tr(x)/2 in the defining two-dimensional SU(2) representation.
    return (2 if x==4 else 0) if x%4==0 else 1


def loop_energy(u,v):
    return energy(mul(mul(u,v),mul(inverse(u),inverse(v))))


def spatial(x):
    return sum(loop_energy(x[i],x[j]) for i,j in combinations(range(3),2))


def analyze(group,a,b,periods,direct=False):
    G=tuple(range(8)) if group=='Q8' else (0,1,4,5)
    assert all(mul(mul(x,y),z)==mul(x,mul(y,z)) for x,y,z in product(G,repeat=3))
    assert all(mul(x,inverse(x))==0 for x in G)
    configs=tuple(product(G,repeat=3))
    def conjugate(x,g):
        return tuple(mul(mul(g,u),inverse(g)) for u in x)
    orbits={}
    for x in configs:
        rep=min(conjugate(x,g) for g in G)
        orbits[rep]=orbits.get(rep,0)+1
    assert len(orbits)==(176 if group=='Q8' else 64) and sum(orbits.values())==len(configs)
    # Three spatial and three temporal plaquettes per time step, each energy <= 2.
    # The exponent of a in one integer weight is twice the total split-step energy.
    weights=[a**i*b**(24-i) for i in range(25)]
    def distance(x,y):
        return sum(energy(mul(u,inverse(v))) for u,v in zip(x,y))
    energies={x:spatial(x) for x in orbits}
    orbits_y={y:[conjugate(y,g) for g in G] for y in orbits}
    def entry(x,y):
        fs=energies[x]+energies[y]
        return orbits[y]*sum(weights[fs+2*distance(x,gy)] for gy in orbits_y[y])
    matrix=np.array([[entry(x,y) for y in orbits] for x in orbits],dtype=object)
    scale=len(G)**4*b**24
    common=reduce(gcd,matrix.flat,scale)
    matrix=matrix//common
    scale//=common
    one=sum(weights[2*sum(loop_energy(x[i],x[j]) for i,j in combinations(range(4),2))]
            for x in product(G,repeat=4))
    assert Fraction(int(matrix.trace()),scale)==Fraction(one,len(G)**4*b**24)
    if direct:
        # The two time links are independent. Sum each explicitly before multiplying.
        # Work on the original triples, without choosing orbit representatives or their weights.
        @lru_cache(None)
        def temporal(u,v,g):
            return energy(mul(mul(u,g),mul(inverse(v),inverse(g))))
        raw_energy=[spatial(x) for x in configs]
        short=[a**(2*e)*b**(12-2*e) for e in range(7)]
        total=0
        for i,x in enumerate(configs):
            for j in range(i+1):
                y=configs[j]
                fwd=sum(short[sum(temporal(u,v,g) for u,v in zip(x,y))] for g in G)
                rev=sum(short[sum(temporal(v,u,g) for u,v in zip(x,y))] for g in G)
                total+=(1 if i==j else 2)*short[raw_energy[i]]*short[raw_energy[j]]*fwd*rev
        trace2=int(np.sum(matrix*matrix.T))
        assert Fraction(trace2,scale**2)==Fraction(total,len(G)**8*b**48)
    for n in periods:
        half=np.linalg.matrix_power(matrix,n//2)
        mass=half*half.T
        z=int(mass.sum())
        layer=half@half
        double_trace=int((layer*layer.T).sum())
        purity=Fraction(double_trace,z*z)
        assert 0<purity<=1
        if group=='C4':
            w=Fraction(a,b)**2
            eigen=[(1+w)**2/4,(1-w*w)/4,(1-w*w)/4,(1-w)**2/4]
            assert Fraction(z,scale**n)==sum(k**n for k in eigen)**3
            assert Fraction(double_trace,scale**(2*n))==sum(k**(2*n) for k in eigen)**3
        k=z2.cost_interval(z,double_trace)
        info=z2.information_interval(mass,z)
        with localcontext() as bounds:
            bounds.prec = 45
            bounds.rounding = ROUND_FLOOR
            if a == b:
                assert purity == 1 and k[0] <= 0 <= k[1] and info[0] <= 0 <= info[1]
            else:
                assert k[1] <= 2*info[0]
        print(group,f'{a}/{b}',n,len(matrix),str(purity),k[0],k[1],info[0],info[1],sep='\t')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('group',choices=('Q8','C4'))
    parser.add_argument('a',type=int);parser.add_argument('b',type=int)
    parser.add_argument('--direct',action='store_true')
    args=parser.parse_args()
    assert 0<args.a<=args.b
    analyze(args.group,args.a,args.b,(2,4,8),args.direct)
