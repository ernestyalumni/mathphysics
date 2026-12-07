"""Two independent thermal panels, exact decimal time-difference contrasts."""
from decimal import Decimal
import math
from pathlib import Path
import statistics
import sys

SCALE=10**24
COUNT=4096
RADIUS=1e-11


def stream(path, period):
    sums=[[0,0],[0,0]]
    with path.open() as f:
        for sample in range(COUNT):
            for level in range(4):
                row=next(f).split()
                if len(row)!=period+1 or int(row[0])!=level:
                    raise ValueError('unexpected level or width')
                if level!=1:
                    continue
                exact=[Decimal(s).scaleb(24) for s in row[1:]]
                if any(v!=v.to_integral() for v in exact):
                    raise ValueError('fixed precision exhausted')
                s=list(map(int,exact))
                d=[s[(i+1)%period]-v for i,v in enumerate(s)]
                for i,v in enumerate(d):
                    j,k=(i+3)%period,(i+4)%period
                    sums[int(sample>=COUNT//2)][0]-=4*v*d[j]
                    sums[int(sample>=COUNT//2)][1]+=v*(4*d[k]-3*d[j])
        if next(f,None) is not None: raise ValueError('unexpected trailing measurement')
    norm=4*period*(COUNT//2)*SCALE**2
    return [[q/norm for q in half] for half in sums]


def main(path):
    samples={}
    for period,base in [(12,202612073200),(24,202612074400)]:
        samples[period]=[]
        for i in range(1,17):
            a,b=stream(path/f'panel-T{period}-{base+i}-plaq.tsv',period)
            means=[(x+y)/2 for x,y in zip(a,b)]
            samples[period].append([*means,*a,*b])
            print('stream',period,base+i,*(f'{v:.14e}' for v in [*means,*a,*b]))
    for k,(observable,critical) in enumerate([('B',1.75305036),('X',2.13144955)]):
        left,right=([x[k] for x in samples[t]] for t in [12,24])
        first,second=(statistics.mean(x[k+off] for x in samples[24])-
                       statistics.mean(x[k+off] for x in samples[12]) for off in [2,4])
        m,n=statistics.mean(left),statistics.mean(right)
        se=math.sqrt((statistics.variance(left)+statistics.variance(right))/16)
        adjustment=2*RADIUS+critical*RADIUS*math.sqrt(2/15)
        lo,hi=n-m-critical*se-adjustment,n-m+critical*se+adjustment
        print('result',observable,*(f'{v:.14e}' for v in [m,n,n-m,se,lo,hi,first,second,max(abs(lo),abs(hi))]))
        if k==0:
            print('equivalent_B',lo> -2.5e-7 and hi<2.5e-7)


if __name__=='__main__':
    main(Path(sys.argv[1]))
