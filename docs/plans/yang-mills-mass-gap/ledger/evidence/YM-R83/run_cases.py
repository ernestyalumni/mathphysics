import concurrent.futures
from pathlib import Path
import json
import os
import subprocess
import sys
import time

base=Path(__file__).resolve().parent
out=base/'cases'
out.mkdir(exist_ok=True)
shapes=('11','21','22','111','211','221','222')
def work(k):
    l,s=k
    dest=out/f'L{l}-{s}.json'
    if dest.exists():
        v=json.loads(dest.read_text())
        assert (v['L'],v['shape'])==(l,s)
        return l,s,'cached'
    start=time.monotonic()
    p=subprocess.run([sys.executable,'gaussian_gluing.py',str(l),s],cwd=base,check=True,stdout=subprocess.PIPE)
    v=json.loads(p.stdout)
    assert (v['L'],v['shape'])==(l,s)
    tmp=dest.with_suffix('.inprogress')
    tmp.write_bytes(p.stdout)
    os.replace(tmp,dest)
    return l,s,'%.3fs'%(time.monotonic()-start)
# Controls preceding the target cases use the implemented arithmetic too.
from gaussian_gluing import Interval, ZERO, ONE, projected
for weights, target in [([],ONE),([(Interval.rational(1,4),1)],Interval.rational(16,15)),
        ([(Interval.rational(1,4),1),(Interval.rational(1,8),1)],Interval.rational(32768,29295))]:
    got,_=projected(weights,1)
    exact=target.transcend('ln')
    assert got.lo <= exact.hi and exact.lo <= got.hi
    assert got.hi-got.lo < 10**32  # 10^-23 after rescaling
print('production arithmetic passed 3 independent closed-form singlet values',flush=True)
# R82/gauss-boxes has c approximately 0.875 at L=2,h=1.
for item in [(2,'111'),(2,'211')]:
    print('first-stage control',work(item),flush=True)
a,b=[json.loads((out/('L2-'+s+'.json')).read_text())['H']['1'] for s in ('111','211')]
from decimal import Decimal
f=Decimal(b[0])/(2*Decimal(a[1]))-1
assert Decimal('0.874')<f<Decimal('0.876'),f
print('R82 L=2 stage 1 matches',f,flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
    for info in pool.map(work,[(l,s) for l in (2,0,4,8,16) for s in shapes]):
        print(*info,flush=True)
