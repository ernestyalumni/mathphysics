# YM-GLUE11r. Error of the six-point Gauss-Legendre rule in tau for the periodic form of YM-GLUE11, estimated from the
# 24-node integrand: interpolate it (monotone cubic), apply the six-point rule, compare with the 24-node rule.
import re, sys, math
import numpy as np
from scipy.interpolate import PchipInterpolator, Akima1DInterpolator
x6, w6 = np.polynomial.legendre.leggauss(6); x24, w24 = np.polynomial.legendre.leggauss(24)
t6, t24 = (x6+1)/2, (x24+1)/2
rng = np.random.default_rng(1)
for h in (2, 3, 4):
    txt = open(sys.argv[1]+f"/run3-h{h}-tau24.txt").read()
    v = np.array([float(b) for a, b in re.findall(r"(\d\.\d{3}):(-?\d+\.\d+)", txt)])
    err = float(re.search(r"Delta = \S+ \+- (\S+)", txt)[1])
    c = 2*2.3898/512
    full = c*np.dot(w24/2, v)
    # noise per node from the total error, taken equal at all nodes
    sig = err/512/c/math.sqrt(np.sum((w24/2)**2))
    out = []
    for f in (PchipInterpolator, Akima1DInterpolator):
        r = lambda y: c*np.dot(w6/2, f(t24, y)(t6))/(c*np.dot(w24/2, y))
        s = [r(v+sig*rng.standard_normal(24)) for _ in range(4000)]
        out.append(f"{f.__name__[:5]} {r(v):.3f}({np.std(s):.3f})")
    print(f"h {h}: 24 nodes {full:.6f}; six-point rule / 24-node rule: {', '.join(out)}")
