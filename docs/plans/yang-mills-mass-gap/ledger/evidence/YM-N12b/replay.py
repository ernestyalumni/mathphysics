"""Independently reconstruct four-lag contrasts from centered raw slice covariances."""
import math
from pathlib import Path
import sys

import numpy as np


def compare(root, exact):
    streams = {(int(parts[1]), int(parts[2])): tuple(map(float, parts[4:9]))
        for line in exact.read_text().splitlines() if (parts := line.split())[0] == 'stream'}
    if len(streams) != 32:
        raise ValueError('expected 32 independent chains')
    maximum = 0.0
    for (period, seed), (target, first, second, radius, variance) in streams.items():
        path = root / f'panel-T{period}-{seed}-plaq.tsv'
        rows = np.loadtxt(path, dtype=np.longdouble).reshape(-1,4,period+1)
        y = rows[:,1,1:]
        centered = y-y.mean(1, keepdims=True)
        c = np.array([(centered*np.roll(centered, -k, 1)).mean(1) for k in range(2,6)])
        x = .75*c[0]-2.5*c[1]+2.75*c[2]-c[3]
        halves = np.split(x,2)
        values = [x.mean(), halves[0].mean(), halves[1].mean(), (centered**2).mean()]
        for value, check in zip(values, [target, first, second, variance]):
            delta = abs(float(value)-check)
            maximum = max(maximum, delta)
            if not math.isclose(float(value), check, rel_tol=2e-13, abs_tol=1e-20):
                raise ValueError(f'centered-covariance disagreement at {period} {seed}')
    print('independent complete-chain replay: 32 seeds, 128 checks')
    print(f'maximum absolute difference against printed decimal calculation: {maximum:.4e}')


if __name__ == '__main__':
    compare(Path(sys.argv[1]), Path(sys.argv[2]))
