"""Exact finite checks of replica endpoint and path affinities using rational arithmetic."""
from fractions import Fraction as F
from itertools import product
from math import isqrt

T = ((F(4), F(1)), (F(1), F(4)))

def power(n):
    A = ((1, 0), (0, 1))
    for _ in range(n):
        A = tuple(tuple(sum(A[i][k] * T[k][j] for k in range(2)) for j in range(2)) for i in range(2))
    return A

def trace_power(n):
    A = power(n)
    return A[0][0] + A[1][1]

def sqrt_exact(q):
    root = F(isqrt(q.numerator), isqrt(q.denominator))
    assert root**2 == q
    return root

def check(n):
    A = power(n // 2)
    Z = trace_power(n)
    purity = trace_power(2*n) / Z**2
    expected = F(0)
    for x,y,u,v in product(range(2), repeat=4):
        a, b = A[x][y]*A[u][v], A[x][v]*A[u][y]
        expected += a*a*(a-b)**2 / (a*a+b*b)
    assert 1 - expected/Z**2 == purity
    # Retain a site and its two neighbors at distance b. Integrate all other links.
    for b in range(1, n // 2 + 1):
        step = power(b)
        back = power(n - 2*b)
        def weight(left, middle, right):
            return step[left][middle] * step[middle][right] * back[right][left]
        lifted = F(0)
        for l,s,r,L,S,R in product(range(2), repeat=6):
            original = weight(l,s,r) * weight(L,S,R)
            exchanged = weight(l,S,r) * weight(L,s,R)
            lifted += sqrt_exact(original * exchanged)
        lifted /= Z**2
        assert lifted == blocked(n, b)
        assert (lifted == purity) if 2*b == n else (lifted < purity)
    print(f'n={n:2} endpoint affinity={float(purity):.9f} one-slice path affinity={float(blocked(n,1)):.9f}')

def blocked(n, b):
    ratio = F(3, 5)
    return (1 + ((1 - ratio**(2*b)) / (1 + ratio**n))**2) / 2

for n in (2,4,8,16,32,64):
    check(n)

# Neutral-sector obstruction to inferring the seed from all twists.
# T=A tensor B, A=J/2+q(I-J/2) on two invariant states, B=J/2 on two exchanged states.
q = F(9,10)
states = tuple(product(range(2), repeat=2))
for n in (2,4,8):
    # Invariant two-state factor has eigenvalues 1 and q; exchangeable factor is a rank-one projector.
    def entry(i,j):
        return (1 + (1 if i[0]==j[0] else -1)*q**n)/4
    Z = sum(entry(i,i) for i in states)
    twisted_ratio = sum(entry(i,(i[0],1-i[1])) for i in states)/Z
    purity = sum(entry(i,j)*entry(j,i) for i in states for j in states)/Z**2
    assert purity == (1 + q**(2*n))/(1 + q**n)**2
    assert twisted_ratio == 1 and purity < F(79,80)
    print(f'neutral control n={n}: purity={float(purity):.9f}, twist ratio={twisted_ratio}')

# Bound -V log(1-delta) between V*delta and V*delta/(1-delta).
# The rational bounds decide all cases here without exponentiating enormous fractions.
for n in (16, 32, 64, 128, 256):
    volume = (2*n)**3
    passing = []
    for b in range(1, n//2 + 1):
        affinity = blocked(n, b)
        lower = volume*(1-affinity)
        upper = lower/affinity
        if upper <= F(1,80):
            passing.append(b)
        else:
            assert lower > F(1,80)
    print(f'n={n:3} independent columns={volume}: first certified block width={min(passing) if passing else "none"}')
