"""Exhaustive rational checks for a finite compact binary bridge with arbitrary site fields."""
from fractions import Fraction as F
from itertools import product

# Same-spin rotor weight 3, different-spin weight 1. Normalized n-step kernel
# on Haar has maximum absolute relative error 2^{-n}.
length=6
block=3
spins=(-1,1)
paths=list(product(spins, repeat=length-1))
sites=range(1,length)
field=F(41,40)
# Center comparison for reversing the sign of one h. The ratio at +/- differs by field^4.
central=(field**2-1)/(field**2+1)
# exp(+/- h) factors along the intermediate bridge, with norm bounded by log(field).
eps=F(1,2)**block
ratio=field**(2*block)*(1+eps)/(1-eps)
delta=(ratio-1)/(ratio+1)

def probs(signs,left,right):
    acc=[F(0)]*(length+1)
    total=F(0)
    for path in paths:
        x=(left,)+path+(right,)
        w=3**sum(x[i]==x[i+1] for i in range(length))
        w*=field**sum(a*b for a,b in zip(path,signs))
        total+=w
        for j in range(length+1):
            if x[j]==1: acc[j]+=w
    return [v/total for v in acc]

catalog={(s,l,r):probs(s,l,r) for s in product(spins,repeat=length-1) for l in spins for r in spins}
nc=nb=0
for (s,l,r),p in catalog.items():
    q=catalog[s,-l,r]
    for j in range(length+1):
        assert abs(p[j]-q[j])<=delta**(j//block)
        nb+=1
    for k in sites:
        flipped=tuple((-v if i==k else v) for i,v in enumerate(s,1))
        q=catalog[flipped,l,r]
        for j in range(length+1):
            assert abs(p[j]-q[j])<=central*delta**(abs(j-k)//block)
            nc+=1
print(len(catalog),"distinct conditional path laws, 32 interiors enumerated per law")
print(nb,"boundary-to-site and",nc,"perturbation-to-site rational inequalities passed")
