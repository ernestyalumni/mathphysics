"""Conditional KL and log-odds width on a finite Z2 gauge control."""
from functools import lru_cache
from math import fsum, log1p
from pathlib import Path
import argparse
import importlib.util

import numpy as np

# Load only the neighboring finite matrix implementation, including under python -I.
spec = importlib.util.spec_from_file_location('z2_control', Path(__file__).with_name('check_z2_information.py'))
z2 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(z2)


@lru_cache(maxsize=8192)
def log_ratio(a,b):
    if a<b:
        return -log_ratio(b,a)
    return log1p((a-b)/b)


def conditional(weights):
    # Expose the low bits first. At level j, the reduced matrix is indexed by j+1 low bits.
    z = int(weights.sum())
    levels = []
    active = weights
    while active.shape[1]>1:
        width = active.shape[1]//2
        w0,w1 = active[:,:width],active[:,width:]
        v0,v1 = list(w0.sum(axis=0)),list(w1.sum(axis=0))
        info = []
        upper = []
        for col,(m0,m1) in enumerate(zip(v0,v1)):
            mass = m0+m1
            for l,r in zip(w0[:,col],w1[:,col]):
                total=l+r
                info.append((l/z)*log_ratio(l*mass,total*m0)+(r/z)*log_ratio(r*mass,total*m1))
                upper.append((total/z)*log_ratio(r*m0,l*m1)**2/8)
        levels.append((fsum(info),fsum(upper)))
        active=w0+w1
    return list(reversed(levels))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('shape',choices=('211','221'))
    parser.add_argument('a',type=int);parser.add_argument('b',type=int)
    parser.add_argument('n',type=int);parser.add_argument('expected_info',type=float)
    args=parser.parse_args()
    assert 0<args.a<=args.b and args.n>=2 and args.n%2==0
    m,_=z2.transfer(tuple(map(int,args.shape)),args.a,args.b)
    half=np.linalg.matrix_power(m,args.n//2)
    rows=conditional(half*half)
    info=fsum(x for x,_ in rows);upper=fsum(x for _,x in rows)
    assert abs(info-args.expected_info)<1e-10
    assert all(-1e-12<=i<=u+1e-12 for i,u in rows)
    print('shape\ta/b\tn\tI\twidth_upper')
    print(f'{args.shape}\t{args.a}/{args.b}\t{args.n}\t{info:.13g}\t{upper:.13g}')
    print('bit\tconditional_KL\twidth_upper')
    for j,(i,u) in enumerate(rows):
        print(f'{j}\t{i:.13g}\t{u:.13g}')


if __name__=='__main__':
    main()
