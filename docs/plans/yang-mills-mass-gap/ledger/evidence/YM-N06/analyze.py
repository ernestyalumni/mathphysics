#!/usr/bin/env python3
"""YM-N06 reduction, as pre-registered: primary energy = effective mass at t=1 plus two jackknife errors."""
import re, glob, math, json, sys
from pathlib import Path
base = Path(__file__).resolve().parent
def num(tok):  # '1.517(16)' -> (1.517, 0.016)
    m = re.fullmatch(r'(-?\d+)\.(\d+)\((\d+)\)', tok)
    if not m: return None
    v = float(m[1] + '.' + m[2]); return v, int(m[3]) * 10 ** (-len(m[2]))
def read(path):
    out = {'meas': None, 'eff': {}, 'fit': {}}
    for line in Path(path).read_text().splitlines():
        if line.startswith('T='): out['meas'] = int(re.search(r'measurements=(\d+)', line)[1])
        if line.startswith('effective mass'):
            for t, tok in re.findall(r't=(\d+): (\S+)', line): out['eff'][int(t)] = num(tok)
        m = re.match(r'\s+\[(\d),(\d)\]: am = (\S+)\s+chi2/dof = (\S+)', line)
        if m: out['fit'][(int(m[1]), int(m[2]))] = (num(m[3]), m[4], 'noise' in line)
    return out
F = lambda s: math.log((1 + s) ** 2 / (1 + s * s))
# a*sqrt(sigma): Teper hep-th/9812187 Table 10 where available (2.2, 2.3, 2.4, 2.5); others interpolated in log, labeled
asig = {2.2: 0.4690, 2.3: 0.3690, 2.4: 0.2660, 2.5: 0.1881}
def a_sigma(b):
    if b in asig: return asig[b], ''
    ks = sorted(asig); 
    if b < ks[0]: lo, hi = ks[0], ks[1]
    elif b > ks[-1]: lo, hi = ks[-2], ks[-1]
    else: lo = max(k for k in ks if k < b); hi = min(k for k in ks if k > b)
    v = math.exp(math.log(asig[lo]) + (b - lo) / (hi - lo) * (math.log(asig[hi]) - math.log(asig[lo])))
    return v, '*'
rows = []
for n, L, where, pat in ((4, 8, 'mac', 't-8x16-{b}-{k}.fit.txt'), (6, 12, 'desktop', 't-12x16-{b}-*-{k}.fit.txt'), (8, 16, 'desktop', 't-16x16-{b}-*-{k}.fit.txt')):
    betas = sorted({re.search(r'x16-(\d\.\d\d)', f)[1] for f in glob.glob(str(base / ('fits-' + where) / f't-{L}x16-*'))})
    for b in betas:
        r = {}
        for k in ('tor', 'plaq'):
            f = glob.glob(str(base / ('fits-' + where) / pat.format(b=b, k=k)))
            r[k] = read(f[0])
        ET, m0 = r['tor']['eff'][1], r['plaq']['eff'][1]
        row = dict(n=n, L=L, beta=float(b), meas=r['tor']['meas'], ET=ET, m0=m0,
                   ET25=r['tor']['fit'].get((2, 5)), ET13=r['tor']['fit'].get((1, 3)),
                   m25=r['plaq']['fit'].get((2, 5)), m13=r['plaq']['fit'].get((1, 3)))
        if ET and m0:
            hiT, hiM = ET[0] + 2 * ET[1], m0[0] + 2 * m0[1]
            row['s_low'] = 3 * math.exp(-n * hiT) + math.exp(-n * hiM)
            row['s_mid'] = 3 * math.exp(-n * ET[0]) + math.exp(-n * m0[0])
            row['bound'] = F(min(row['s_low'], 1)); row['bound_mid'] = F(min(row['s_mid'], 1))
        row['asig'], row['flag'] = a_sigma(float(b)); row['phys'] = n * row['asig']
        rows.append(row)
json.dump(rows, open(base / 'reduction.json', 'w'), indent=1, default=str)
fmt = lambda x: 'nan' if not x else f'{x[0]:.4f}({x[1]:.4f})'
fmtf = lambda x: '-' if not x else (f'{x[0][0]:.3f}({x[0][1]:.3f}) chi2 {x[1]}' + (' NOISE' if x[2] else '')) if x[0] else 'nan'
print('n L beta meas | E_T eff(1) | m0 eff(1) | s_low (E+2err) | bound F(s_low) | central | n*a*sqrt(sigma) | seed needs s<=0.00629')
for r in rows:
    print(f"{r['n']} {r['L']:2d} {r['beta']:.2f} {r['meas']:8d} | {fmt(r['ET'])} | {fmt(r['m0'])} | {r.get('s_low', float('nan')):.5f} | {r.get('bound', float('nan')):.5f} | {r.get('bound_mid', float('nan')):.5f} | {r['phys']:.2f}{r['flag']} | {'EXCLUDED' if r.get('s_low', 0) > 0.00629 else 'not excluded'}")
print('\nsecondary windows: E_T [2,5] | E_T [1,3] | m0 [2,5] | m0 [1,3]')
for r in rows:
    print(f"{r['n']} {r['beta']:.2f} | {fmtf(r['ET25'])} | {fmtf(r['ET13'])} | {fmtf(r['m25'])} | {fmtf(r['m13'])}")
print('\nNambu-Goto check E_T vs sigma L - pi/(3L):')
for r in rows:
    if r['ET']:
        sig = r['asig'] ** 2; ng = sig * r['L'] - math.pi / (3 * r['L'])
        print(f"{r['n']} {r['beta']:.2f} L*a*sqrt(sigma)={r['L']*r['asig']:.2f}{r['flag']}  E_T={r['ET'][0]:.4f}  NG={ng:.4f}  ratio={r['ET'][0]/ng:.3f}")
