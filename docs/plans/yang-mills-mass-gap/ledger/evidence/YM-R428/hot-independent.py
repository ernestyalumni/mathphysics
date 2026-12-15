import sys
import numpy as np
from scipy.special import spherical_in, eval_legendre

HDR = "beta ell D L e o o2 o3 asym leak min_eig h v loss".split()
BET = [0.1, 0.6, 1.2, 1.4, 1.6, 2.0]; ELL = [2, 3]; DD = [9, 16]; LL = [2, 4, 8, 16, 32, 64]
nan = float('nan')
H = np.atleast_1d(np.genfromtxt(sys.argv[1], delimiter=',', names=True))
DG = np.atleast_2d(np.genfromtxt(sys.argv[2], delimiter=','))
K4 = lambda b, l, d, L: (round(float(b), 9), int(round(l)), int(round(d)), int(round(L)))
fails = []

# ---- full-set check
R, dup = {}, 0
for r in H:
    k = K4(r['beta'], r['ell'], r['D'], r['L'])
    dup += k in R
    R[k] = r
exp = [K4(b, l, d, L) for b in BET for l in ELL for d in DD for L in LL]
if list(H.dtype.names) != HDR or len(H) != 144 or dup or set(R) != set(exp):
    fails.append('full set mismatch: rows=%d dup=%d missing=%d' % (len(H), dup, len(set(exp) - set(R))))

# ---- per-row classification and printing
G, nres = {}, 0
for k in exp:
    if k not in R:
        continue
    r = R[k]; b, l, d, L = k
    e, o, o2, o3 = (float(r[n]) for n in ('e', 'o', 'o2', 'o3'))
    why = []
    if not (e > 0 and o > 0): why.append('nonpositive-or-missing-odd')
    elif not (1e-10 < o / e < 1): why.append('ratio-window')
    if not (r['asym'] <= 1e-8): why.append('asym')
    if not (r['leak'] <= 1e-8): why.append('leak')
    if not (r['min_eig'] >= -1e-8): why.append('min_eig')
    if not (np.max([abs(o2 - o), abs(o3 - o)]) <= 1e-5 * o): why.append('odd-multiplet')
    g = float(np.log(e / o) / (L / 2)) if (e > 0 and o > 0) else nan
    if not why:
        G[k] = g; nres += 1
    if L > 2 and not (r['h'] <= d and r['v'] <= d):
        fails.append('rank above cap at %s' % (k,))
    print('beta=%g ell=%d D=%d L=%d log_gap=%.12g %s h=%d v=%d loss=%.3e' % (
        b, l, d, L, g, 'RESOLVED' if not why else 'UNRESOLVED[' + ','.join(why) + ']',
        r['h'], r['v'], r['loss']))
print('resolved %d, unresolved %d of %d expected' % (nres, len(R) - nres, len(exp)))

# ---- control: L=2 independent of D
def lg(r): return float(np.log(r['e'] / r['o']))
if all(K4(b, l, d, 2) in R for b in BET for l in ELL for d in DD):
    eg, er = [], []
    for b in BET:
        for l in ELL:
            a, c = R[K4(b, l, 9, 2)], R[K4(b, l, 16, 2)]
            eg.append(abs(lg(a) - lg(c)))
            er += [abs(float(a[n]) - float(c[n])) for n in ('e', 'o', 'o2', 'o3')]
    mg, mr = np.max(eg), np.max(er)
    print('L=2 D-independence: max |dg|=%.3e max |d raw spectrum|=%.3e' % (mg, mr))
    if not (mg <= 1e-10 and mr <= 1e-10):
        fails.append('L=2 depends on D')

# ---- control: independent L=2 via product grid, Legendre kernel, 256-dim dual transfer
xg, wg = np.polynomial.legendre.leggauss(8)
ph = 2 * np.pi * np.arange(16) / 16
Nn = np.array([[np.sqrt(1 - x * x) * np.cos(p), np.sqrt(1 - x * x) * np.sin(p), x] for x in xg for p in ph])
w = np.repeat(wg / 2 / 16, 16)
perm = np.array([(7 - i) * 16 + (j + 8) % 16 for i in range(8) for j in range(16)])
XX = np.clip(Nn @ Nn.T, -1, 1)

def indep(b, l):
    K = sum((2 * k + 1) * spherical_in(k, b) * eval_legendre(k, XX) for k in range(l + 1))
    lam, V = np.linalg.eigh(np.sqrt(w)[:, None] * K * np.sqrt(w)[None, :])
    m = (l + 1) ** 2
    lam, V = lam[-m:], V[:, -m:]
    Phi = V * np.sqrt(lam)
    Pm = V.T @ V[perm]
    Y = (Phi[:, :, None] * Phi[:, None, :]).reshape(len(w), -1)
    M = (Y.T @ (K ** 2) @ Y).reshape(m, m, m, m).transpose(0, 2, 1, 3).reshape(m * m, m * m)
    M = (M + M.T) / 2
    S = np.kron(Pm, Pm); sv, U = np.linalg.eigh((S + S.T) / 2)
    sec = lambda msk: np.sort(np.linalg.eigvalsh(U[:, msk].T @ M @ U[:, msk]))[::-1]
    ev, od = sec(sv > 0), sec(sv < 0)
    if len(od) == 0 or not (ev[0] >= np.max(od) and ev[0] > 0 and od[0] > 0):
        return nan
    return float(np.log(ev[0] / od[0]))

errs = []
for b in BET:
    for l in ELL:
        gi = indep(b, l)
        for d in DD:
            k = K4(b, l, d, 2)
            errs.append(abs(gi - lg(R[k])) if k in R else nan)
        print('indep L=2 beta=%g ell=%d log_gap=%.12g' % (b, l, gi))
mx = np.max(errs)
print('independent L=2 log-gap max error = %.3e (tol 2e-8)' % mx)
if not (mx <= 2e-8):
    fails.append('independent L=2 mismatch')

# ---- decisions, screens
def g(b, l, d, L): return G.get(K4(b, l, d, L), nan)
def rel(x, y): return abs(x - y) / abs(y)
def dl(b):
    rows = [q for q in DG if abs(q[0] - b) < 1e-9 and int(round(q[1])) == 4 and int(round(q[2])) == 4]
    return float(rows[0][4]) if rows else nan

if fails:
    print('CONTROL FAILURE, REJECT; decisions H1-H3 and screens WITHHELD:')
    for f in fails: print('  ' + f)
    sys.exit(1)
tri = lambda c, ok: str(bool(c)) if ok else 'UNDETERMINED(no direct row)'
m1 = rel(g(0.1, 3, 16, 4), dl(0.1)); m2 = rel(g(2.0, 3, 9, 4), dl(2.0))
print('H1 L=4 beta=0.1 D=16 ell=3: g=%.8g direct gZ=%.8g mismatch=%.3e -> H1 %s' % (
    g(0.1, 3, 16, 4), dl(0.1), m1, tri(m1 <= 0.01, dl(0.1) == dl(0.1))))
print('H2 L=4 beta=2 D=9 ell=3: g=%.8g direct gZ=%.8g mismatch=%.3e resolved=%s -> H2 %s' % (
    g(2.0, 3, 9, 4), dl(2.0), m2, K4(2.0, 3, 9, 4) in G, tri(not (m2 <= 0.01), dl(2.0) == dl(2.0))))
c3 = rel(g(1.4, 3, 9, 32), g(1.4, 3, 16, 32))
print('H3 L=32 beta=1.4 ell=3: g9=%.8g g16=%.8g change=%.3e -> H3 %s' % (
    g(1.4, 3, 9, 32), g(1.4, 3, 16, 32), c3, bool(not (c3 <= 0.02))))
for b in BET:
    q = {}
    for L in (32, 64):
        for l in ELL: q['D L%d ell%d' % (L, l)] = rel(g(b, l, 9, L), g(b, l, 16, L))
        q['ell L%d D16' % L] = rel(g(b, 2, 16, L), g(b, 3, 16, L))
    q['L32to64 ell3 D16'] = rel(g(b, 3, 16, 32), g(b, 3, 16, 64))
    q['L4 direct ell3 D16'] = rel(g(b, 3, 16, 4), dl(b))
    print('beta=%g ' % b + ' '.join('%s=%.3e' % kv for kv in q.items()))
    print('SCREEN beta=%g: %s (all comparisons resolved and <=2%%; a pass does not establish scaling)' % (
        b, 'PASS' if all(v <= 0.02 for v in q.values()) else 'FAIL'))
print('Note: no-compression and paired-moment controls are in separate files; decisions need them too.')