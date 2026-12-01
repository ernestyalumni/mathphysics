"""Exact finite compressions, hidden parity controls and rare-cycle weights."""
from fractions import Fraction as F
from itertools import product

def gram(A):
    return [[sum(x*y for x,y in zip(row,col)) for col in A] for row in A]
def fourth(A):
    return sum(x*x for row in gram(A) for x in row)
def scale2(A):
    return sum(x*x for row in A for x in row)

def example(kind,a,b,c,d):
    states=list(product((0,1),repeat=2))
    def entry(x,y):
        first=a if x[0]==y[0] else b
        second=(c if x[1]==y[1] else d) if kind=="product" else (c if ((sum(x)-sum(y))%2==0) else d)
        return first*second
    A=[[F(entry(x,y)) for y in states] for x in states]
    Z=scale2(A)
    projected=[[sum(A[i][j] for i in (2*u,2*u+1) for j in (2*v,2*v+1))/2
                for v in (0,1)] for u in (0,1)]
    lower=F(fourth(projected),Z**2)
    full=F(fourth(A),Z**2)
    coarse=F(fourth([[a,b],[b,a]]),scale2([[a,b],[b,a]])**2)
    affinity_sq=F((c+d)**2,2*(c*c+d*d))
    assert lower==coarse*affinity_sq**2 and lower<=full<=coarse
    # Rational threshold comparison -log(P)<=1/P-1.
    seed_certified=(1/lower-1<=F(1,45))
    print(kind,a,b,c,d,lower,full,coarse,seed_certified,sep="\t")

print("case\ta\tb\tc\td\tlower\tfull\tupper\tsufficient")
for kind in ("product","parity"):
    for a,b in ((1,1),(3,1),(21,20)):
        for c,d in ((1,1),(3,1),(11,10)):
            example(kind,a,b,c,d)

# h is an off-diagonal amplitude prior to normalizing; Z restores the probability scale.
for h in (F(1,10),F(1,100),F(1,1000),F(1,10000)):
    M=[[1,h,F(1,3)],[h,1,F(1,3)],[F(1,3),F(1,3),1]]
    Z=scale2(M)
    H=gram(M)
    normalizer=fourth(M)
    pi=[[M[a][b]*sum(H[a][k]*M[k][b] for k in range(3))/normalizer for b in range(3)] for a in range(3)]
    assert sum(map(sum,pi))==1
    ratio=pi[0][1]/(h*h/Z)
    assert ratio >= F(1,100)/h
    print("raw h",h,"cycle weight divided by cell probability",ratio)
