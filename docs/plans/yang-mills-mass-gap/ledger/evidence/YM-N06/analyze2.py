#!/usr/bin/env python3
"""YM-N06: crossings in physical units with the scale measured on the same lattices, and momentum-state estimates."""
import json, math, itertools
from pathlib import Path
base = Path(__file__).resolve().parent
rows = json.load(open(base / 'reduction.json'))
F = lambda s: math.log((1 + s) ** 2 / (1 + s * s))
ev = lambda x: eval(x) if isinstance(x, str) else x
TH = 1 / 80
def disp_sum(m, n, L, dims):
    """sum over lattice momenta in `dims` directions of exp(-n E(p)), cosh E = cosh m + sum (1 - cos p_i)."""
    tot = 0.0
    for k in itertools.product(range(L), repeat=dims):
        c = math.cosh(m) + sum(1 - math.cos(2 * math.pi * ki / L) for ki in k)
        tot += math.exp(-n * math.acosh(c))
    return tot
out = []
for r in rows:
    n, L = r['n'], r['L']
    ET, m0 = ev(r['ET']), ev(r['m0'])
    sig = (ET[0] + math.pi / (3 * L)) / L          # leading Nambu-Goto, from our own torelon energy
    x = n * math.sqrt(sig)
    s0 = 3 * math.exp(-n * (ET[0] + 2 * ET[1])) + math.exp(-n * (m0[0] + 2 * m0[1]))
    sg = 3 * math.exp(-n * ET[0]) + disp_sum(m0[0], n, L, 3)              # pre-registered estimate
    sgt = 3 * disp_sum(ET[0], n, L, 2) + disp_sum(m0[0], n, L, 3)         # exploratory: torelon transverse momenta too
    out.append(dict(n=n, beta=r['beta'], x=x, asig=math.sqrt(sig), bound=F(min(s0, 1)), est=F(min(sg, 1)), est2=F(min(sgt, 1)), nET=n * ET[0], nm=n * m0[0]))
print('n beta  a*sqrt(sigma)_own  n*a*sqrt(sigma)  n*E_T  n*m0  bound  est(glueball momenta)  est2(+torelon momenta)')
for o in out: print(f"{o['n']} {o['beta']:.2f}  {o['asig']:.4f}  {o['x']:.3f}  {o['nET']:.2f}  {o['nm']:.2f}  {o['bound']:.5f}  {o['est']:.5f}  {o['est2']:.5f}")
def crossing(n, key):
    pts = sorted([(o['x'], o[key], o['beta']) for o in out if o['n'] == n])
    for (x1, v1, b1), (x2, v2, b2) in zip(pts, pts[1:]):
        if (v1 - TH) * (v2 - TH) <= 0:
            t = (math.log(TH) - math.log(v1)) / (math.log(v2) - math.log(v1))
            return x1 + t * (x2 - x1), b1 + t * (b2 - b1)
    return None
print('\ncrossing of 1/80 (log-linear interpolation between neighboring couplings): n  x=n*a*sqrt(sigma)  beta')
res = {}
for key in ('bound', 'est', 'est2'):
    for n in (4, 6, 8):
        c = crossing(n, key); res[(key, n)] = c
        print(key, n, 'none' if not c else f'{c[0]:.3f}  {c[1]:.3f}')
json.dump({f'{k[0]}-{k[1]}': v for k, v in res.items()}, open(base / 'crossings.json', 'w'), indent=1)
