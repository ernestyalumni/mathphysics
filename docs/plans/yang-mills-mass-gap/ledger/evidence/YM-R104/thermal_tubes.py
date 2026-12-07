"""Exact finite controls for physical four-link tubes on a temporal double cover."""
from collections import Counter
from itertools import product
from fractions import Fraction as F

def cycles_four(side):
    vertices = list(product(range(side), repeat=3))
    def neighbors(site):
        for i in range(3):
            for step in (-1, 1):
                q = list(site)
                q[i] = (q[i] + step) % side
                yield tuple(q)
    cycles = set()
    for a in vertices:
        for b in neighbors(a):
            for c in neighbors(b):
                if c == a: continue
                for d in neighbors(c):
                    if d == b or a not in neighbors(d): continue
                    cycles.add(tuple(sorted([tuple(sorted(edge)) for edge in
                                             ((a,b),(b,c),(c,d),(d,a))])))
    return cycles

for L in (4,5,6):
    count=len(cycles_four(L))
    expected=3*L**3 + (3*L**2 if L == 4 else 0)
    assert count == expected
    print(f'SU(2) fundamental four-cycle supports on side {L}: {count}')

# Full binary Wilson theory on two adjacent spatial squares x a periodic time
# circle. Each cut is a binary spatial cycle. The horizontal filling between
# two successive cycles is unique on this open, simply connected strip.
def trace_poly(period):
    weights = (0,4,4,6)
    out = Counter()
    for first in range(4):
        paths={(first,0):1}
        for _ in range(period):
            nxt=Counter()
            for (old,degree),a in paths.items():
                for new in range(4):
                    extra = weights[new] + (old^new).bit_count()
                    nxt[new,degree+extra] += a
            paths=nxt
        for (last,degree),a in paths.items():
            if last == first: out[degree]+=a
    return out

for m in (3,4,5,7):
    short,long=trace_poly(m),trace_poly(2*m)
    diff=Counter()
    for i,a in short.items():
        for j,b in short.items(): diff[i+j]+=a*b
    diff.subtract(long)
    lead=min(n for n,a in diff.items() if a)
    assert (lead,diff[lead])==(4*m,4)
    print(f'full binary two-square cover m={m}: first term {diff[lead]} u^{lead}')

# Electric sector on the same two-square graph for the quaternion subgroup of
# SU(2). At t=tanh(beta/2), the temporal eigenvalues are 1, t²/(2-t²)
# for the three sign representations and t/(2-t²) for the SU(2) doublet.
# Local Haar projection computes the actual physical multiplicity.
chars=[(1,1,1,1,1),(1,1,1,-1,-1),(1,1,-1,1,-1),
       (1,1,-1,-1,1),(2,-2,0,0,0)]
sizes=(1,1,2,2,2)
from functools import lru_cache
from math import prod
@lru_cache(None)
def invariants(reps):
    trace=sum(sz*prod(chars[r][i] for r in reps) for i,sz in enumerate(sizes))
    assert trace%8==0
    return trace//8
edges=[(0,1),(1,4),(4,3),(3,0),(1,2),(2,5),(5,4)]
cost=(0,2,2,2,1)
spectrum=Counter()
for assignment in product(range(5),repeat=7):
    degree=sum(cost[r] for r in assignment)
    if degree>5: continue
    mult=prod(invariants(tuple(sorted(assignment[j] for j,pair in enumerate(edges) if v in pair))) for v in range(6))
    if mult: spectrum[degree]+=mult
assert dict(spectrum)=={0:1,4:2}
print('projected quaternion electric multiplicities through grade five:',sorted(spectrum.items()))

# The same fundamental Haar two-link integral holds in compact SU(2) and Q8.
# Unit quaternions map to their standard complex 2x2 matrices. Characters are
# 2 Re(q). For all Q8 target pairs, the averaging channel implements chi(A B)/2.
def mul(x,y):
    a,b,c,d=x; e,f,g,h=y
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)
group=list({tuple(sign*int(j==i) for j in range(4)) for i in range(4) for sign in (-1,1)})
for a,b in product(group,repeat=2):
    total=F(0)
    for q in group:
        inv=(q[0],-q[1],-q[2],-q[3])
        total+=F(4*mul(a,q)[0]*mul(inv,b)[0],8)
    assert total==mul(a,b)[0]
print('all 64 noncommutative doublet contraction identities passed')
