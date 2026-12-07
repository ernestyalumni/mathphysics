"""Exact character residual enclosures for one compact physical square."""
from fractions import Fraction as F
from math import isqrt

# B=1. Class functions with Haar measure have orthonormal characters indexed d=1,...
# The magnetic multiplier is (chi_2)/2. Clebsch-Gordan couples d only to d±1.
# At b>0 for this bipartite Jacobi operator, use two explicit trial characters.
def multiply(v,b):
    out = [F(0)]*(len(v)+1)
    for n,x in enumerate(v):
        out[n] += 2*((n+1)**2-1)*x
        if n: out[n-1] -= b*x/2
        out[n+1] -= b*x/2
    return out

def residual(v, energy, b):
    hv = multiply(v,b)
    return sum((h-energy*x)**2 for h,x in zip(hv,v+[0]))/sum(x*x for x in v)

for b in [F(1,10), F(1,100), F(1,1000)]:
    # First-order trial eigenvectors, residual controls distance to the entire
    # spectrum by the spectral theorem. Min-max separates which eigenvalue.
    trials = [([F(1), b/12],F(0)), ([-b/12,F(1),b/20],F(6))]
    scale = 10**10
    def radius(v,E):
        square = residual(v,E,b) * scale**2
        return F(isqrt(square.numerator // square.denominator)+1, scale)
    radii = [radius(v,E) for v,E in trials]
    for (v,E),d in zip(trials,radii): assert d < b and d < 1
    # ||b*tau||<=b and the next free energy is 16. These two spectral points
    # belong respectively to the first and second disjoint eigenvalue windows.
    err = sum(radii)
    print(f'b={float(b):g}: isolated-square physical gap in [{float(6-err):.10f}, {float(6+err):.10f}]')
    assert err <= b*b
# Validate the animal-sum numbers conservatively using Euler's number < 11/4.
d,D=14,32768
u=32*F(11,4)/D
assert d*d*u < 1
print('upper bound on incompatibility sum / size =', (d+1)*u/(1-d*d*u))
assert (d+1)*u/(1-d*d*u) < 1
