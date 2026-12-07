"""Integer four-time contrasts and worst-case printing radii from individual Wilson slices."""
from decimal import Decimal
from fractions import Fraction as Q
from hashlib import sha256
from math import pi, tan
from pathlib import Path
import re
import sys

NT = 16
SCALE = 10**18
WEIGHT_SCALE = 10**19
TRAINED = tuple(int(Decimal(x)*WEIGHT_SCALE) for x in (
    '-0.0045446272046650235','0.1428564777598028','-0.4706939946221983','0.8706425997803182'))
FIXED = (0, 0, 0, WEIGHT_SCALE)
SPEC = [('learned-q.5-s1',TRAINED,2,1),('learned-q.75-s1',TRAINED,3,1),
        ('level16-q.5-s1',FIXED,2,1),('level16-q.5-s2',FIXED,2,2)]
SHIFTS = {e:10**(18+e-12) for e in range(-5,2)}
DEN = 4*NT*(SCALE*WEIGHT_SCALE)**2
SOURCE = re.compile(rb'^-?[0-9]\.[0-9]{12}e[+-]?[0-9]+$')


def decimal_token(token):
    assert SOURCE.fullmatch(token)
    mantissa, exponent = token.split(b'e')
    step = SHIFTS[int(exponent)]
    value = int(mantissa.replace(b'.',b''))*step
    assert abs(value) <= SCALE and step%2 == 0
    return value,step//2


def differences(levels, weights):
    value = [sum(w*levels[i][t][0] for i,w in enumerate(weights)) for t in range(NT)]
    error = [sum(abs(w)*levels[i][t][1] for i,w in enumerate(weights)) for t in range(NT)]
    return ([(value[(t+1)%NT]-value[t]) for t in range(NT)],
            [(error[(t+1)%NT]+error[t]) for t in range(NT)])


def contrast(diff, error, p, s):
    value=radius=0
    for t,(x,ex) in enumerate(zip(diff,error)):
        i,j=(t+s+2)%NT,(t+s+1)%NT
        value += x*(4*diff[i]-p*diff[j])
        radius += 4*(ex*(abs(diff[i])+error[i])+abs(x)*error[i])
        radius += p*(ex*(abs(diff[j])+error[j])+abs(x)*error[j])
    return value,radius


def file_stats(path):
    counts=0
    rows=[]
    digest=sha256()
    maxtoken=0
    with path.open('rb') as src:
        for raw in src:
            digest.update(raw)
            parts=raw.split()
            assert len(parts)==NT+1 and int(parts[0])==counts%4
            rows.append([decimal_token(x) for x in parts[1:]])
            maxtoken=max(maxtoken,max(e for _,e in rows[-1]))
            counts+=1
            if len(rows)==4:
                diffs={w:differences(rows,w) for w in (TRAINED,FIXED)}
                yield [contrast(*diffs[w],p,s) for _,w,p,s in SPEC]
                rows=[]
    print(f'{path.name} SHA256 {digest.hexdigest()} complete {counts//4} trailing rows {len(rows)} max raw radius {maxtoken/SCALE:.2e}')


def fmt(x):
    return f'{float(x):+.12e}'


def analyze(folder):
    critical=1/tan(pi*0.00625)
    for n,beta in enumerate(['2.55','2.60','2.65','2.70']):
        estimates=[]
        for seed in (8641+n,8651+n):
            values=list(file_stats(folder/f't-32x16-{beta}-{seed}-plaq.tsv'))
            half=len(values)//2
            assert half and len(values)%2==0
            stream=[]
            for i,(label,*_) in enumerate(SPEC):
                val=[v[i][0] for v in values]
                center=Q(sum(val),DEN*len(val))
                rad=Q(sum(v[i][1] for v in values),DEN*len(val))
                halves=[Q(sum(a),DEN*len(a)) for a in [val[:half],val[half:]]]
                stream.append((center,rad,halves))
                print(f'  {label} mean {fmt(center)} radius {fmt(rad)} halves {fmt(halves[0])} {fmt(halves[1])}')
            estimates.append(stream)
        for i,(label,*_) in enumerate(SPEC):
            (a,ar,ah),(b,br,bh)=(r[i] for r in estimates)
            center=(a+b)/2
            radius=(ar+br)/2
            # df=1: sampling SE=|a-b|/2. The unknown serialization can change
            # both the center and that SE. Also report the full outer interval.
            se=abs(a-b)/2
            half_width=critical*float(se)
            full=half_width+(1+critical)*float(radius)
            print(f'BETA {beta} {label} mean {fmt(center)} radius {fmt(radius)} SE {fmt(se)} sample interval {fmt(float(center)-half_width)} {fmt(float(center)+half_width)} outer {fmt(float(center)-full)} {fmt(float(center)+full)} all four halves positive {all(x>0 for x in ah+bh)}')


if __name__=='__main__':
    analyze(Path(sys.argv[1]))
