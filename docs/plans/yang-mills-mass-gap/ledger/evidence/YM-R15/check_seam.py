"""Exact plaquette-by-plaquette gluing of two four-dimensional one-site tori."""
import argparse
import importlib.util
from fractions import Fraction
from itertools import product
from pathlib import Path

import numpy as np

q8_path = Path(__file__).resolve().parents[1]/'YM-R13/check_quaternion.py'
spec = importlib.util.spec_from_file_location('quaternions', q8_path)
quat = importlib.util.module_from_spec(spec)
spec.loader.exec_module(quat)


def plaquette(u, v, g):
    return quat.energy(quat.mul(quat.mul(u, g), quat.mul(quat.inverse(v), quat.inverse(g))))


def histograms(group):
    # Energies have range 0..24 for twelve plaquettes. Stage k has replaced k
    # of the six temporal plaquettes, retaining both spatial actions in full.
    configs = np.array(list(product(group, repeat=3)), dtype=np.int8)
    spatial = np.array([quat.spatial(tuple(map(int, x))) for x in configs], dtype=np.int8)
    energy = np.zeros((8, 8, 8), dtype=np.int8)
    for u, v, g in product(group, repeat=3):
        energy[u, v, g] = plaquette(u, v, g)
    g = np.array(group, dtype=np.int8)
    fixed = [energy[configs[:,i,None], configs[:,i,None], g] for i in range(3)]
    out = np.zeros((7, 25), dtype=np.int64)
    for index, x in enumerate(configs):
        current = (spatial[index] + spatial)[:,None,None] + sum(f[index] for f in fixed)[None,:,None] + sum(fixed)[:,None,:]
        out[0] += np.bincount(current.ravel(), minlength=25)
        for i in range(3):
            across = energy[x[i], configs[:,i,None], g]
            current += (across-fixed[i][index])[:,:,None]
            out[1+i] += np.bincount(current.ravel(), minlength=25)
        for i in range(3):
            across = energy[configs[:,i,None], x[i], g]
            current += (across-fixed[i])[:,None,:]
            out[4+i] += np.bincount(current.ravel(), minlength=25)
    assert all(int(row.sum()) == len(group)**8 for row in out)
    return out


def endpoint_reference(group, w):
    configs = list(product(group, repeat=3))
    orbit = {}
    for x in configs:
        rep = min(tuple(quat.mul(quat.mul(g, u), quat.inverse(g)) for u in x) for g in group)
        orbit[rep] = orbit.get(rep,0)+1
    # Temporal gauge-link average and the representative's counting weight.
    # Split spatial action asymmetrically; tracing the square counts each once.
    pw = [w**n for n in range(13)]
    def kernel(x, y):
        temporal = sum(pw[sum(plaquette(u,v,g) for u,v in zip(x,y))] for g in group)
        return orbit[y]*pw[quat.spatial(x)]*temporal
    matrix = [[kernel(x,y) for y in orbit] for x in orbit]
    count = len(matrix)
    tr1 = sum(matrix[i][i] for i in range(count))/len(group)**4
    tr2 = sum(matrix[i][j]*matrix[j][i] for i in range(count) for j in range(count))/len(group)**8
    return tr1**2, tr2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('group', choices=['Q8','C4'])
    args = parser.parse_args()
    group = tuple(range(8)) if args.group == 'Q8' else (0,1,4,5)
    hist = histograms(group)
    print('group\tw\tstage\tnormalized Z\tZ_stage/Z_initial\tZ_stage/Z_previous')
    for w in (Fraction(1),Fraction(4,9),Fraction(1,4)):
        zs = [sum(int(n)*w**e for e,n in enumerate(row))/len(group)**8 for row in hist]
        assert (zs[0],zs[-1]) == endpoint_reference(group,w)
        for k,z in enumerate(zs):
            print(args.group,w,k,z,z/zs[0],z/zs[max(0,k-1)],sep='\t')


if __name__ == '__main__':
    main()
