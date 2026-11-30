"""Separate solvable product control for the distinction between one step and a slab."""
from fractions import Fraction as F
from math import log, exp, expm1, log1p

# K=[[1,t],[t,1]], V=N^3 independent sites. Take N=m^2, t=1/m.
# Use logarithms for the huge one-step odds and direct expm1 for small impurity.
print("N volume step-log-odds exact-slab-log-odds stable-purity-deficit")
for m in (2,3,4,6,8,12,16,24,32):
    n=m*m
    sites=n**3
    t=F(1,m)
    excited=F(1-t,1+t)**n
    z=float(excited)
    full=sites*(log1p(z*z)-2*log1p(z))
    log_odds=sites*(log1p(z)-log1p(-z))
    print(n,sites,f"{sites*log(m):.6g}",f"{log_odds:.8g}",f"{-expm1(full):.8g}")
