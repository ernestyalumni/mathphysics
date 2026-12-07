"""Bound the T=12 second-difference weight above its exact contrast threshold."""
import math
from pathlib import Path
import statistics
import sys

import numpy as np

CRITICAL = 2.13144955
RADIUS = 1e-11
N = 16


def intervals(values):
    mean = statistics.mean(values)
    se = statistics.stdev(values)/math.sqrt(N)
    allowance = RADIUS*(1+CRITICAL/math.sqrt(N-1))
    return mean, se, mean-CRITICAL*se-allowance, mean+CRITICAL*se+allowance


def main(root):
    fits = []
    for i in range(1,N+1):
        seed = 202612072400+i
        rows = np.loadtxt(root/f'panel-T12-{seed}-plaq.tsv',dtype=np.longdouble).reshape(4096,4,13)
        y = rows[:,1,1:]
        d = np.roll(y,-1,1)-y
        h = -np.mean(d*np.roll(d,-3,1))
        x = np.mean(d*(np.roll(d,-4,1)-.75*np.roll(d,-3,1)))
        centered = y-y.mean(1,keepdims=True)
        lag = [np.mean(centered*np.roll(centered,-k,1)) for k in [2,3,4]]
        assert abs(h-(lag[0]-2*lag[1]+lag[2]))<1e-18
        fits.append((float(x), float(h)))
        print('stream', seed, f'{float(h):.14e}')
    num, den = map(intervals,zip(*fits))
    print('X (mean, SE, lower, upper)', *(f'{v:.12e}' for v in num))
    print('D2 (mean, SE, lower, upper)', *(f'{v:.12e}' for v in den))
    plug = max(0,num[0]/(.75*den[0])) if den[0]>0 else 0.
    bound = max(0,num[2]/(.75*den[3])) if den[3]>0 else 0.
    print(f'fast thermal D2 fraction: plug-in lower {plug:.10f}, approximate 95% population lower {bound:.10f}')


if __name__=='__main__':
    main(Path(sys.argv[1]))
