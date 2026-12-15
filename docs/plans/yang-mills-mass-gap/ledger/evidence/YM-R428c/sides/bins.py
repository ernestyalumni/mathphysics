"""Outward finite Mehler sums and bins for the six L5e sides."""
import hashlib
import itertools
import json
import math
import struct
import sys
from collections import Counter
from pathlib import Path

here=Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1]/'YM-R83'))
import gaussian_gluing as g

H=8192
SIZES=(8,128,12,16,32,64)
LENGTH=64*H
G=g.SCALE


def powers(step,limit):
    base=step.transcend('exp')
    low=[base.power(n) for n in range(1024)]
    big=base.power(1024)
    high=[big.power(n) for n in range(limit//1024+1)]
    def lookup(n):
        assert 0<=n<=limit
        return low[n%1024]*high[n//1024]
    return lookup


def enclose(L):
    # Positive exponential comparison is safe even when the final price
    # of a high mode no longer fits the fixed-point grid.
    lim=L*H
    scale=powers(g.PI.over(2*H*L),lim)
    price=powers(g.ZERO-g.PI.over(2*H),lim)
    s=[g.sin_half_interval(k,L).square() for k in range(L+1)]
    exact=[]
    mult=Counter()
    buf=bytearray()
    for i,j,k in itertools.combinations_with_replacement(range(L+1),3):
        if not j:
            continue
        z=s[i]+s[j]+s[k]
        t=(g.ONE+z).sqrt()+z.sqrt()
        r=int(math.log(t.hi/G)*2*L*H/math.pi)
        assert 0<r<lim and scale(r).hi<t.lo<=t.hi<scale(r+1).lo
        m=(1 if i==k else 3 if i==j or j==k else 6)*(1+int(i!=0))
        buf.extend(struct.pack('<IIIII',i,j,k,r,m))
        exact.append(((g.ONE/t).power(L),m))
        mult[r]+=m
    assert sum(mult.values())==2*L**3+3*L**2
    assert mult[min(mult)]==3 and 1+(LENGTH-1)//min(mult)<64
    dest=Path(f'modes-{L}.bin')
    dest.write_bytes(struct.pack('<III',L,H,len(exact))+buf)
    report={'L':L,'H':H,'orbit_count':len(exact),'minimum':min(mult),
            'sha256':hashlib.sha256(dest.read_bytes()).hexdigest()}
    for key in ('true','down','up'):
        spec=exact if key=='true' else [(price(j+int(key=='up')),m) for j,m in mult.items()]
        lz,n=g.projected(spec,1)
        assert n==sum(mult.values())
        w=lz.transcend('exp')
        assert w.lo>G and 10**20*(w.hi-w.lo)<w.lo
        report[key]=[w.lo,w.hi]
    assert report['up'][1]<report['true'][0]<report['true'][1]<report['down'][0]
    bound=(g.PI.times(32)).transcend('exp')*g.Interval(*report['down'])
    report['count_max']=(bound.hi+G-1)//G
    assert report['count_max']<2**174
    print(json.dumps(report,sort_keys=True),flush=True)


if __name__=='__main__':
    for L in SIZES:
        enclose(L)
