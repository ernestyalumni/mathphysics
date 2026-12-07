"""Independently compute all fresh seed and half contrasts by centered raw lags."""
from pathlib import Path
import sys
import numpy as np

def main(root,exact):
    records=[row.split() for row in exact.read_text().splitlines() if row.startswith('stream ')]
    assert len(records)==32
    err=0.
    for _,period,seed,*expected in records:
        t=int(period)
        y=np.loadtxt(root/f'panel-T{t}-{seed}-plaq.tsv',dtype=np.longdouble).reshape(4096,4,t+1)[:,1,1:]
        z=y-y.mean(1,keepdims=True)
        a,b,c,e=[(z*np.roll(z,-k,1)).mean(1) for k in range(2,6)]
        B=a-2*b+c
        X=.75*a-2.5*b+2.75*c-e
        calculated=[f.mean() for sl in [slice(None),slice(0,2048),slice(2048,None)] for f in [B[sl],X[sl]]]
        err=max(err,*[abs(float(v)-float(s)) for v,s in zip(calculated,expected)])
    assert err<1e-18
    print(f'centered four-lag replay: 32 seeds, 192 means/halves; maximum absolute disagreement {err:.5e}')

if __name__=='__main__': main(Path(sys.argv[1]),Path(sys.argv[2]))
