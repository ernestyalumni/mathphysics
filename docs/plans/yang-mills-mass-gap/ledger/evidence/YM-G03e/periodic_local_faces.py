"""Exact 2^4 local Wilson leading matrix using discrete Fourier and sphere cubature."""
from fractions import Fraction as F
from itertools import combinations, product
from functools import lru_cache

axes=range(4)
orient=list(combinations(axes,2))
sites=list(product(range(2),repeat=4))
W=len(sites)
zero=(0,)*4


def vector(s,a):
    i,j=a
    return [s[i]*(k==j)-s[j]*(k==i) for k in axes]


def dot(x,y): return sum(a*b for a,b in zip(x,y))


@lru_cache(None)
def field(r,a,b):
    return sum((-1)**dot(r,k)*F(dot(vector(k,a),vector(k,b)),dot(k,k))
        for k in sites if any(k))/W


# A degree-four sphere cubature: 1/3 on the eight axis points, 2/3 on the sixteen cube points.
sphere=[]
for i in axes:
    for sign in (-1,1):
        sphere.append(([F(sign*(j==i)) for j in axes],F(1,24)))
for signs in product([-1,1],repeat=4):
    sphere.append(([F(x,2) for x in signs],F(1,24)))
assert sum(w for _,w in sphere)==1
for i in axes:
    for j in axes:
        assert sum(w*s[i]**2*s[j]**2 for s,w in sphere)==(F(1,8) if i==j else F(1,24))


@lru_cache(None)
def value(r,a,b):
    P=field(r,a,b)
    raw=F(0); mx=F(0); my=F(0)
    for s,w in sphere:
        ba,bb=vector(s,a),vector(s,b)
        qa,qb,qab=dot(ba,ba),dot(bb,bb),dot(ba,bb)
        # Conditional centered two-square covariance across the three color directions.
        centered=(2*(P+qab/W)**2+P**2)/2
        ma=F(3,2)*field(zero,a,a)+qa/W
        mb=F(3,2)*field(zero,b,b)+qb/W
        raw+=w*(centered+ma*mb)
        mx+=w*ma; my+=w*mb
    direct=raw-mx*my
    common=len(set(a)&set(b))
    kappa=[F(-1,12),F(1,24),F(5,12)][common]
    closed=F(3,2)*P**2+(P/W if a==b else 0)+kappa/W**2
    assert direct==closed
    return direct


total=F(0)
for r in sites:
    free=F(3,2)*sum(field(r,a,b)**2 for a in orient for b in orient)
    actual=sum(value(r,a,b) for a in orient for b in orient)
    assert actual-free==(F(3,W) if r==zero else 0)
    assert value(r,(0,1),(2,3))==-F(1,12*W**2)
    total+=W*actual
    if r in (zero,(0,0,0,1),(1,1,1,1)):
        print('displacement',r,'scalar',actual,'nonzero-mode',free,'complementary',value(r,(0,1),(2,3)))
assert total==F(9*W-3,2)
print(f'{len(sites)*len(orient)**2} independent local covariance comparisons, global scalar variance {total}')
