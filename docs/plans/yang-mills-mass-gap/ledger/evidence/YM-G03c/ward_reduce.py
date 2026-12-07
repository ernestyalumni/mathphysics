"""Apply the registered independent-chain and equilibration checks to the Wilson Hessian."""
import csv
import hashlib
from math import sqrt
from pathlib import Path
from statistics import mean, stdev
import sys

CELLS = [(4,1.), (4,2.), (4,2.4), (4,3.), (6,2.4)]


def se(values):
    return stdev(values) / sqrt(len(values))


def score(effect, scale):
    if scale:
        return effect / scale
    return 0. if effect == 0 else float('inf')


def chain(file, side, beta, rep):
    with file.open() as f:
        raw = list(csv.DictReader(f, delimiter='\t'))
    assert len(raw) == 80
    result = []
    for ix,row in enumerate(raw,1):
        assert (int(row['side']),float(row['beta']),int(row['replica']),int(row['bin'])) == (side,beta,rep,ix)
        m,v,w,dis = (float(row[z]) for z in ('m','v','w','disjoint'))
        parallel = -beta*m + beta**2*(v+2*w)/3
        other = -beta*m + beta**2*(v-2*w)/3
        result.append(((9*parallel+3*other)/2, parallel, other, m, v, w, dis))
    return result


def main(root):
    root = Path(root)
    for cell,(side,beta) in enumerate(CELLS):
        rows = [chain(root/f'cell{cell}-rep{rep}.tsv',side,beta,rep) for rep in range(8)]
        print(f'L={side} beta={beta:g}')
        means = [list(map(mean, zip(*r))) for r in rows]
        stats = list(zip(*means))
        h, para, perp, m, v, w, dis = stats
        def halves(col):
            return [mean(x[col] for x in r[:40])-mean(x[col] for x in r[40:]) for r in rows]
        for col,data,label in [(0,h,'primary'),(1,para,'parallel'),(2,perp,'perpendicular')]:
            delta = halves(col)
            hot = score(mean(data[1::2])-mean(data[::2]),sqrt(se(data[1::2])**2+se(data[::2])**2))
            half = score(mean(delta),se(delta))
            control = score(mean(dis),se(dis))
            dev = 3.499483*se(data)
            mu = mean(data)
            print(f'  {label} {mu:.9f} bounds [{mu-dev:.9f}, {mu+dev:.9f}] hot-cold t {hot:.3f} half t {half:.3f} disjoint t {control:.3f} checks {max(abs(hot),abs(half),abs(control))<=4}')
        print(f'  m {mean(m):.9f} v {mean(v):.9f} w {mean(w):.9f} disjoint {mean(dis):.9f}')
    print('SHA-256 fixed raw chains:')
    for p in sorted(root.glob('cell*-rep*.tsv')):
        assert 'partial' not in p.name
        print(hashlib.sha256(p.read_bytes()).hexdigest(),p.name)


if __name__ == '__main__':
    main(sys.argv[1])
