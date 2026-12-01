"""Exact center-orbit controls on flat toral SU(2) triples, modulo one global Weyl inversion."""
from itertools import product
from collections import Counter
from fractions import Fraction as F

def quotient(z,m):
    return min(z,tuple((-x)%m for x in z))

for m in (2,4,6,8,12,16):
    classes = {quotient(z,m) for z in product(range(m),repeat=3)}
    counts = Counter()
    for z in sorted(classes):
        images = {quotient(tuple((x+bit*m//2)%m for x,bit in zip(z,signs)),m)
                  for signs in product((0,1),repeat=3)}
        assert len(images) in (4,8)
        special = (all(4*x%m==0 for x in z) and any(2*x%m!=0 for x in z))
        assert (len(images)==4)==special
        assert sum(F(1,len(images))**2 for _ in images) <= F(1,4)
        counts[len(images)] += 1
    print("torus modulus",m,"classes",len(classes),"at orbit size 4 and 8:",counts[4],counts[8])
