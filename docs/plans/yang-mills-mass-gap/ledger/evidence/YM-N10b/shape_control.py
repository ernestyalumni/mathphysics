"""Deterministic finite-32-panel coverage calculation for the hostile shape example."""
from math import sqrt
import numpy as np
from scipy.integrate import quad_vec
from scipy.stats import binom, ncx2, nct, norm

N, DF, CRIT, Q = 32, 31, 2.04, .05
MARGIN = .05119485-.0224747583
SIGMA = sqrt((MARGIN/(CRIT+.842))**2-.003**2)/1.1

def mixture(amplitude):
    # One panel's additional shape signal is C*(Bernoulli(q)-q).
    c=2.3467*.15*amplitude
    result=np.zeros(2)
    for k in range(N+1):
        prob=binom.pmf(k,N,Q)
        if prob<1e-14:
            continue
        b=c*(k/N-Q)
        noncentral=c*c*k*(1-k/N)/(N*SIGMA**2)
        def integrand(v):
            half=CRIT*SIGMA*sqrt(v/DF)
            power=norm.sf((half-MARGIN-b)/SIGMA)
            coverage=norm.cdf((half-b)/SIGMA)-norm.cdf((-half-b)/SIGMA)
            return ncx2.pdf(v,DF,noncentral)*np.array([power,coverage])
        up=ncx2.ppf(1-1e-12,DF,noncentral)
        result+=prob*quad_vec(integrand,0,up,epsabs=2e-10)[0]
    return c*sqrt(Q*(1-Q)/N),result[0],result[1]

print(f"pure normal with estimated panel variance: power {nct.sf(CRIT,DF,2.882):.10f}")
print(f"zero hits: pilot {(1-Q)**3:.10f}; confirmation {(1-Q)**N:.10f}")
print(f"model standard error of sample mean from Markov noise {SIGMA:.10f}")
for a in [0.5,1.0]:
    s,p,c=mixture(a)
    print(f"feature {a:.1f}: shape SE {s:.10f}, rejection {p:.10f}, coverage {c:.10f}")
