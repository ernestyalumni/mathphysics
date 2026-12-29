"""Exact checks for the finite arithmetic in YM-R4C2. No lattice simulation."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import prod

G = range(16)
triples = Counter()
tilted = Counter()
patterns = Counter()
shapes = Counter()
for h in product(G, repeat=3):
    S = {0}
    for x in h:
        S |= {g ^ x for g in S}
    r = len(S).bit_length()-1
    q = 16 // len(S)
    triples[r] += 1
    if r == 1:
        shapes[r,sum(x != 0 for x in h)] += 1
    elif r == 2:
        x,y,z = h
        shapes[r, 1 if 0 in h else 2 if len(set(h)) < 3 else 3] += 1
    else:
        shapes[r,0] += 1
    tilted[r] += sum(x != 0 for x in h) > r
    # Compute the actual action on cosets, counting 1- and 2-cycles.
    reps = [min(g ^ s for s in S) for g in G]
    labels = set(reps)
    for g in G:
        action = {x: reps[x ^ g] for x in labels}
        assert all(action[action[x]] == x for x in labels)
        fixed = sum(x == y for x,y in action.items())
        assert fixed == (q if g in S else 0)
        patterns[r, fixed, (q-fixed)//2] += 1
for r in range(4):
    rank_count = prod((16-2**i)*(8-2**i) for i in range(r)) // prod(
        2**r-2**i for i in range(r))
    assert rank_count == triples[r]
    print("rank, triples, tilted:", r, triples[r], tilted[r])
assert [shapes[key] for key in sorted(shapes)] == [1,45,45,15,630,630,210,2520]
assert sum(patterns.values()) == 16**4
print("full rank:", patterns[3,0,1])
assert Q(patterns[3,0,1],16**4) == Q(315,1024)

x = Q(1,45)
for terminal, ceiling in [(17,24), (44,50)]:
    B = x
    increments = []
    for j in range(3):
        assert B < Q(1,9)
        cost = Q(29,50)*B*B
        increments.append((8 >> j)*cost)
        B = 2*B+cost
    increments.append(terminal*x*x)
    U = 0
    delta = []
    for r in range(4):
        L = sum(increments[r:])
        assert 0 <= L < 1
        U += Q(triples[r],4096)*L/(1-L)
        delta.append(L/(1-L)/x**2)
    if terminal == 17:
        assert sum(increments)/x**2 < Q(5034,100)
        assert Q(5034,100)/(16-(17*x)**2) < Q(16,5)
        assert all(v < c for v,c in zip(delta,[52,47,37,18]))
        loss = delta[1]+2*delta[2]+4*delta[3]
        assert loss < 190
        print("rank deficit ceiling in thousandths:", -(-1000*loss//1))
    coeff = Q(15,16)*U/x**2
    assert coeff < ceiling
    print("terminal, coefficient upper rounded to 1/1000:", terminal,
          -(-1000*coeff//1), "thousandths")

for scale,limit in [(2,6335),(3,6288)]:
    e = Q(24,289)*Q(17,45)**scale
    y = (1+e)/16 + Q(1,10000)
    assert y < Q(limit,100000)
    print("scale, upper return:", scale, y)
for limit, target in [(6290, Q(1,45)), (6335, Q(1,18))]:
    excess = 16*Q(limit,100000)/Q(9999,10000)-1
    assert excess < 315*target/(1024+709*target)
    print("return ceiling, implied cost ceiling:", Q(limit,100000), target)

# Directly enumerate a full-rank penalty and a zero-tuple reward.
# Both preserve nonnegative Fourier slices. Recompute the joint TV
# distance and the lower bound from the retained rectangular events.
rows = []
for h in product(G, repeat=3):
    S = {0}
    for x in h:
        S |= {g ^ x for g in S}
    row = [31 if len(S)==8 and g not in S else 32 for g in G]
    if not any(h):
        row[0] += 1
    for w in G:
        assert sum((-1)**bin(w & g).count("1")*v for g,v in enumerate(row)) >= 0
    rows.append(row)
Z = sum(map(sum, rows))
excess = Q(16*sum(row[0] for row in rows),Z)-1
tv = Q(sum(abs(v*65536-Z) for row in rows for v in row),2*Z*65536)
assert excess/16 <= tv <= 15*excess/4
coeffs = [Q((triples[r]-tilted[r])*(16-2**r),20160) for r in range(4)]
assert coeffs == [Q(1,1344),Q(1,32),Q(3,8),1]
A = 1+coeffs[0]
assert excess >= 315*A/(1024*31+709*A)
print("TV and rank lower bound:", len(rows)*16, "tuples")

# (8a): check the fourth-power inequality and the tail interpolation
# without rounding, for l=n/4. Here Z(lengths)=1+2^(-volume).
for n in (4,8,12):
    def box(*sides):
        return 1+Q(1,2**prod(sides))
    z2 = box(n,n,2*n,2*n)
    z3 = box(n,2*n,2*n,2*n)
    z4 = box(2*n,2*n,2*n,2*n)
    X = box(n//2,n,2*n,2*n)
    Y = box(n//2,2*n,2*n,2*n)
    assert X**4 >= Y**2 >= z3**3/z4
    # (X-sqrt(z2))^3 <= (X-1)^3; multiply out the H and z2 powers.
    assert (X-1)**3*z2 <= box(n//4,n,2*n,2*n)**2*(z2*z2-z3)
print("half-period interpolation: 3 examples")

# Uniform constants used for insertion of shifted seams.
B = Q(1,40)
assert B/(1-B)**2 <= Q(1,36)
assert Q(37,36)**3 < Q(11,10)
y = B+8*B*B
assert y <= Q(1,32)
assert y/(1-y) <= 2*B
z = Q(32,31)*y*y
assert 2*z/(1-2*z) <= Q(5,2)*y*y <= 4*B*B
assert 8/(1-2*B) <= 10
assert Q(170,40*11*8) < Q(1,2)

# Compare digit wrapping to the two invariants of the tilted plane.
# For the ordinary Z^2 graph, x,y and x',y' are equivalent precisely
# when both inverse basis coordinates differ by integers.
for M in (2,4,6):
    def fingerprint(x,y):
        return ((3*x+4*y)%(25*M),(-4*x+3*y)%(25*M))
    def wrap(x,y):
        carry,x = divmod(x,M)
        return x,(y+7*M*carry)%(25*M)
    points = list(product(range(M),range(25*M)))
    assert len(set(fingerprint(*p) for p in points)) == len(points)
    for x,y in points:
        for a,b in ((1,0),(-1,0),(0,1),(0,-1),(3*M,4*M),(-4*M,3*M)):
            assert fingerprint(*wrap(x+a,y+b)) == fingerprint(x+a,y+b)
print("shift constants and (3,4) tilt: passed")
