"""Registered reduction for YM-R428. Run without -O. Inputs A B arm cpu, in order."""
import csv
import math
import sys

betas = [0.1,0.3,0.6,1.,1.2,1.4,1.6,1.8,2.]
core = {(b,L,n) for b in betas for L in range(2,7)
        for n in range(2, 7 if L<=3 else 9-L)}
assert __debug__ and len(core)==144 and len(sys.argv)==5

def load(name,select):
    seen={}
    with open(name) as src:
        rows=csv.reader(src)
        assert next(rows)=='beta,L,n,e,x,z,re,rx,rz'.split(',')
        for b,L,n,*data in rows:
            key=(float(b),int(L),int(n))
            assert key not in seen
            e,x,z,*res=map(float,data)
            assert len(res)==3 and all(0<=r<=1e-8 for r in res), (key,res)
            assert math.isfinite(e) and 0<min(x,z)<=max(x,z)<e and math.isfinite(x+z)
            seen[key]=(e,x,z)
    assert set(seen)=={k for k in core if select(*k)}
    return seen

allrows=load(sys.argv[1],lambda b,L,n:L<=3)
allrows.update(load(sys.argv[2],lambda b,L,n:L>=4))
for width in [2,3]:
    local=load(sys.argv[width+1],lambda b,L,n:L==width and n<=3)
    diff=max(abs(a/c-1) for key in local for a,c in zip(local[key],allrows[key]))
    print("replica",width,len(local),diff,file=sys.stderr)
    assert diff<2e-7

def gap(b,L,n,c=2):
    v=allrows[b,L,n]
    return math.log(v[0]/v[c])

for b,L,n in sorted(core):
    x,z=gap(b,L,n,1),gap(b,L,n)
    print(b,L,n,x,z,abs(x-z)/z,sep=',')
for b in betas:
    z=gap(b,4,4)
    width=abs(gap(b,3,4)/z-1)
    angular=abs(gap(b,4,3)/z-1)
    split=abs(gap(b,4,4,1)/z-1)
    fine=abs(gap(b,3,5)/gap(b,3,6)-1)
    print("screen",b,z,width,angular,split,fine,max(width,angular,split)>.01,file=sys.stderr)
    if b==.1:
        sc=-math.log(b/3)-2*b/3+b*b/15
        print("P1",z-sc,abs(z-sc)<.001,"P4",width<.01,file=sys.stderr)
    if b==2:
        coarse=abs(gap(b,4,3,1)/gap(b,4,3)-1)
        print("P2",coarse,max(angular,coarse)>.01,"P3",width>.10,file=sys.stderr)

