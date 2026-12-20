"""Small exact CPU controls for a three-face SU(2) Wilson corner."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import factorial, prod

EDGES = [(0,1),(0,2),(0,3),(1,4),(2,4),(1,5),(3,5),(2,6),(3,6)]
INCIDENT = [[i for i,e in enumerate(EDGES) if v in e] for v in range(7)]
CORE = [0,1,2,3,5,7]
GRID = [F(0),F(1,10),F(1,2),F(1),F(11949,5000)]

def allowed(labels):
    for indices in INCIDENT:
        sides = [labels[i] for i in indices]
        if sum(sides)%2 or 2*max(sides)>sum(sides):
            return False
    return True

def square_bound(labels):
    core = [labels[i] for i in CORE]
    active = {n for n in core if n}
    if len(active)==1 and all(sum(labels[i]>0 for i in row) in (0,2)
                              for row in INCIDENT):
        return (1+max(active))**2
    return prod(n+1 for n in core)

def exp_upper(x):
    partial = sum(x**n/factorial(n) for n in range(33))
    return partial + x**33/factorial(33)/(1-x/34)

def sphere_moment(indices):
    if any(n%2 for n in indices):
        return F(0)
    halves = [n//2 for n in indices]
    return F(prod(prod(range(1,2*k,2)) for k in halves),
             prod(range(4,4+2*sum(halves),2)))

def cubature(indices):
    # Sign averaging on subgroup orbits axes, four half-coordinates, pair axes.
    if any(n%2 for n in indices):
        return F(0)
    degree = sum(indices)
    used = sum(n>0 for n in indices)
    axes = 8 if not used else 2 if used==1 else 0
    half = F(16,2**degree)
    pairs = [24,12,4,0,0][used] * F(1,2**(degree//2))
    return (axes+half+pairs)/48, (axes+half)/24

def local_gram(beta):
    a,b = 1+beta/2,beta/2
    # Expansion in characters chi_0,chi_1,chi_2 using x=chi_1/2.
    coeff = [a*a+b*b/4,a*b,b*b/4]
    def by_fusion(n,m):
        return sum(coeff[j] for j in range(abs(n-m),min(n+m,2)+1,2))
    chars = [[1],[0,2],[-1,0,4]]
    gram = [[by_fusion(n,m) for m in range(3)] for n in range(3)]
    for n,m in product(range(3),repeat=2):
        value = sum(a_i*b_j*c_k*sphere_moment((i+j+k,0,0,0))
                    for i,a_i in enumerate(chars[n]) for j,b_j in enumerate(chars[m])
                    for k,c_k in enumerate([a*a,2*a*b,b*b]))
        assert gram[n][m]==value
    labels = [(0,0,0)]+[tuple(j if k==i else 0 for k in range(3))
                         for i in range(3) for j in [1,2]]
    return [[prod(gram[i][j] for i,j in zip(s,t)) for t in labels] for s in labels]

def main():
    labels = [s for s in product(range(3),repeat=9) if allowed(s)]
    counts = Counter(sum(s[i]==1 for i in CORE) for s in labels)
    assert counts=={0:15,3:20,4:12}
    assert sum(max(s)<=1 for s in labels)==8
    print("degree2_rank", len(labels), sorted(counts.items()))
    for indices in product(range(7),repeat=4):
        if sum(indices)<=6 and all(n%2==0 for n in indices):
            assert cubature(indices)[0]==sphere_moment(indices)
    print("sixth_moment_exact_and_24", *cubature((6,0,0,0)))
    for beta in GRID:
        z = 1+beta+5*beta**2/8
        a = (1,(beta+beta**2)/(4*z),beta**2/(24*z))
        weights = [prod(a[j] for j in s) for s in labels]
        epsilon = sum(w*square_bound(s) for s,w in zip(labels,weights) if any(s))
        ratio = exp_upper(2*beta)/(1+2*beta+2*beta**2)
        lo = 1-epsilon
        hi = (1+epsilon)*ratio**9
        tv = (hi-lo)/(hi+lo) if lo>0 else F(1)
        print("beta",beta,"epsilon",epsilon,"W_tv_up", float(tv),"poly_pass",
              3*epsilon**2<=1, "ordinary_pass", 3*tv**2<=1)
        print("traces",*(str(sum(w**p for w in weights)) for p in [1,2,4,6]))
        print("principal_gram",*(str(v) for row in local_gram(beta) for v in row))
if __name__=="__main__":
    main()
