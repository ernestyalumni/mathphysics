import sys, json, math, csv
from itertools import product

TOL = 1e-8
BETAS = [0.6, 1.2, 1.4, 1.5, 1.6, 2.0]
DS = [32, 64, 96]
JS = [0, 1]
LS = [2, 4, 8, 16, 32, 64]
DIAG = ['asym', 'normerr', 'gramerr', 'isoerr', 'roterr', 'parerr']
KEYS = ['beta', 'ell', 'D', 'j', 'L', 's', 'log_scale', 'kmin', 'blocks'] + DIAG


class Bad(Exception):
    pass


def fail(m):
    raise Bad(m)


def num(x, n):
    if isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x):
        fail('non-finite or non-numeric %s' % n)
    return float(x)


def integer(x, n):
    v = num(x, n)
    if v != int(v):
        fail('non-integer %s' % n)
    return int(v)


def parse(rec):
    if not isinstance(rec, dict):
        fail('record is not an object')
    for k in KEYS:
        if k not in rec:
            fail('missing key %s' % k)
    r = {'beta': num(rec['beta'], 'beta')}
    for k in ('ell', 'D', 'j', 'L', 's'):
        r[k] = integer(rec[k], k)
    for k in ['log_scale', 'kmin'] + DIAG:
        r[k] = num(rec[k], k)
    for k in DIAG:
        if abs(r[k]) > TOL:
            fail('diagnostic %s=%g exceeds tolerance' % (k, r[k]))
    s = r['s']
    if s != ((r['ell'] + 1) ** 2 if r['L'] == 2 else r['D']):
        fail('wrong bond dimension s=%d at %s' % (s, (r['beta'], r['ell'], r['D'], r['L'])))
    if not isinstance(rec['blocks'], list):
        fail('blocks not a list')
    seen, dim, ents = set(), {1: 0, -1: 0}, []
    for b in rec['blocks']:
        if not isinstance(b, list) or len(b) != 3 or not isinstance(b[2], list) or not b[2]:
            fail('malformed block')
        J, pi = integer(b[0], 'J'), integer(b[1], 'pi')
        if J < 0 or pi not in (1, -1) or (J, pi) in seen:
            fail('bad or duplicate (J,pi)')
        seen.add((J, pi))
        for x in b[2]:
            ents.append((num(x, 'eigenvalue'), 2 * J + 1))
        dim[pi] += (2 * J + 1) * len(b[2])
    if dim[1] + dim[-1] != s * s:
        fail('multiplicities sum to %d, expected %d at %s' % (dim[1] + dim[-1], s * s, (r['beta'], r['ell'], r['D'], r['j'], r['L'])))
    q2 = dim[1] - dim[-1]
    q = math.isqrt(max(q2, 0))
    if q2 < 0 or q * q != q2 or q > s or (s - q) % 2:
        fail('parity dimensions inconsistent with a bond split')
    pa, pb = (s + q) // 2, (s - q) // 2
    if dim[1] != pa * pa + pb * pb or dim[-1] != 2 * pa * pb:
        fail('parity dimension mismatch')
    if r['L'] == 2:
        l = r['ell']
        pe = sum(2 * i + 1 for i in range(l + 1) if i % 2 == 0)
        po = sum(2 * i + 1 for i in range(l + 1) if i % 2)
        if q != abs(pe - po):
            fail('width-2 parity dimensions disagree with ell=%d' % l)
    mx = max(abs(l) for l, _ in ents)
    if mx == 0:
        fail('zero spectrum')
    if r['kmin'] >= 0 and min(l for l, _ in ents) / mx < -TOL:
        fail('negative transfer eigenvalue with nonnegative link minimum')
    r['ents'] = ents
    return r


def load(p):
    out = {}
    with open(p) as f:
        for line in f:
            if line.strip():
                r = parse(json.loads(line))
                k = (round(r['beta'], 9), r['ell'], r['D'], r['j'], r['L'])
                if k in out:
                    fail('duplicate record %s' % (k,))
                out[k] = r
    return out


def lse(ts):
    m = max(ts)
    return m + math.log(sum(math.exp(t - m) for t in ts))


def reduce(recs):
    res = {}
    for k, r in recs.items():
        k2 = k[:4] + (2,)
        if k2 not in recs:
            fail('missing width-2 record for %s' % (k,))
        e2, L = recs[k2], r['L']
        m2 = max(abs(l) for l, _ in e2['ents'])
        logS = L * (e2['log_scale'] + math.log(m2)) + math.log(sum(mu * (abs(l) / m2) ** L for l, mu in e2['ents']))
        en = sorted(((math.log(abs(l)) + r['log_scale'] - 0.5 * logS, mu) for l, mu in r['ents'] if l != 0), reverse=True)
        lr = lse([2 * x + math.log(mu) for x, mu in en])
        lost = -math.expm1(lr)
        if lost < -TOL or (L == 2 and lost > TOL):
            fail('retained mass violation lost=%g at %s' % (lost, k))
        lost = max(lost, 0.0)
        r0 = en[0][0]
        r1 = r0 if en[0][1] >= 2 else (en[1][0] if len(en) > 1 else -math.inf)
        g = r0 - r1
        a = math.exp(2 * r1) + lost
        lower = max(0.0, r0 - 0.5 * math.log(a)) if a > 0 else math.inf
        upper = 0.5 * math.log(math.exp(2 * r0) + lost) - r1
        if lower > g + 1e-12 or g > upper + 1e-12:
            fail('loss inequality violated at %s' % (k,))
        pur = sum(mu * math.exp(4 * x) for x, mu in en)
        if pur > math.exp(2 * lr) * (1 + 1e-12) or r0 > 1e-8:
            if pur > math.exp(2 * lr) * (1 + 1e-12) or r0 > 1e-12 + 0.0 and math.exp(2 * r0) > 1 + TOL:
                fail('summed-square bound violated at %s' % (k,))
        res[k] = dict(g=g, lost=lost, lower=lower, upper=upper, pur=pur, lr=lr, kmin=r['kmin'])
    return res


def dif(a, b):
    return 0.0 if a == b else abs(a - b)


def rc(a, b):
    return abs((a - b) / b) if b and math.isfinite(a) and math.isfinite(b) else math.inf


def main():
    a = sys.argv
    bad = []
    try:
        core = {}
        ells = set()
        for p in (a[1], a[2]):
            d = load(p)
            e = {k[1] for k in d}
            if len(e) != 1:
                fail('file %s does not hold exactly one ell' % p)
            ells |= e
            core.update(d)
        if ells != {3, 4}:
            fail('ell values are %s, expected {3,4}' % sorted(ells))
        exp = {(round(b, 9), l, D, j, L) for b, l, D, j, L in product(BETAS, (3, 4), DS, JS, LS)}
        if set(core) != exp:
            fail('record set mismatch: %d missing, %d unexpected' % (len(exp - set(core)), len(set(core) - exp)))
        rep = load(a[3])
        for k in rep:
            if k[:4] != (1.4, 3, 32, 1):
                fail('repeat record outside control cell: %s' % (k,))
        if not all((1.4, 3, 32, 1, L) in rep for L in (2, 4, 8)):
            fail('repeat control lacks L=2,4,8')
        res, rres = reduce(core), reduce(rep)
        hot = []
        with open(a[4]) as f:
            for row in csv.DictReader(f):
                if int(float(row['ell'])) == 3 and int(float(row['D'])) == 16 and int(float(row['L'])) == 2:
                    e, o = float(row['e']), float(row['o'])
                    if not (e > 0 and o > 0):
                        fail('nonpositive e or o in hot.csv')
                    hot.append((round(float(row['beta']), 9), math.log(e / o)))
        prior = []
        with open(a[5]) as f:
            for row in csv.reader(f):
                if row and any(x.strip() for x in row):
                    prior.append((float(row[0]), int(float(row[1])), int(float(row[2])), float(row[4])))
    except (Bad, OSError, ValueError, KeyError, IndexError) as ex:
        print('REJECT: %s' % ex, file=sys.stderr)
        return 1

    out = sys.stdout
    for k in sorted(res, key=lambda k: (k[1], k[0], k[2], k[3], k[4])):
        v = res[k]
        out.write('%.14g %d %d %d %d %s\n' % (k[0], k[1], k[2], k[3], k[4], ' '.join('%.14g' % v[x] for x in ('g', 'lost', 'lower', 'upper', 'pur', 'lr'))))

    err = sys.stderr
    P = lambda s: print(s, file=err)
    P('records: %d core, %d repeat; all structural gates passed' % (len(res), len(rep)))
    # width-2 independence of D, j
    for b, l in product(BETAS, (3, 4)):
        gs = [res[(round(b, 9), l, D, j, 2)]['g'] for D in DS for j in JS]
        if max(gs) - min(gs) > 1e-8:
            bad.append('width-2 gap varies with D,j at beta=%g ell=%d' % (b, l))
    # R428 degree-3 control
    n = 0
    for b, gp in hot:
        for D, j in product(DS, JS):
            k = (b, 3, D, j, 2)
            if k in res:
                n += 1
                d = abs(res[k]['g'] - gp)
                if d > 2e-7:
                    bad.append('R428 width-2 gap differs by %.3g at %s' % (d, k))
    P('R428 width-2 comparisons: %d' % n)
    if n == 0:
        bad.append('no shared beta with R428 control')
    # repeat control
    for k in sorted(rres, key=lambda k: k[4]):
        dg, dl = dif(rres[k]['g'], res[k]['g']), dif(rres[k]['lost'], res[k]['lost'])
        P('repeat L=%d dg=%.3g dlost=%.3g' % (k[4], dg, dl))
        if k[4] in (2, 4, 8) and (dg > 1e-6 or dl > 1e-6):
            bad.append('repeat control differs at L=%d' % k[4])
    R = lambda b, l, D, j, L: res[(round(b, 9), l, D, j, L)]
    # predictions
    x = R(1.4, 3, 96, 1, 4)['g']
    pz = [gz for b, L, nn, gz in prior if abs(b - 1.4) < 1e-9 and L == 4 and nn == 4]
    P('B1 gap=%.8g prior gZ=%s rel=%s pass=%s' % (x, pz, [rc(x, z) for z in pz], bool(pz) and all(rc(x, z) < 0.05 for z in pz)))
    P('B2 lost=%.8g pass=%s' % (R(2.0, 4, 96, 1, 32)['lost'], R(2.0, 4, 96, 1, 32)['lost'] > 0.9))
    r1, r0 = R(1.4, 4, 64, 1, 4)['lr'], R(1.4, 4, 64, 0, 4)['lr']
    P('B3 log_retained j1=%.10g j0=%.10g pass=%s' % (r1, r0, r1 >= r0))
    lw = {}
    for D, j in product(DS, JS):
        m = None
        for L in LS:
            if R(1.4, 4, D, j, L)['lower'] > 0:
                m = L
            else:
                break
        lw[(D, j)] = m
    P('B4 largest passing width (D,j)->L: %s pass=%s' % (lw, lw[(96, 1)] is not None and lw[(96, 1)] < 64))
    for l in (3, 4):
        for L in LS[1:]:
            c = [(R(b, l, D, 1, L)['lost'] < R(b, l, D, 0, L)['lost']) for b in BETAS for D in DS]
            P('j reduces lost: ell=%d L=%d %d/%d' % (l, L, sum(c), len(c)))
    for b in BETAS:
        c = [R(b, 4, 96, 1, L) for L in (32, 64)]
        ch = []
        for i, L in enumerate((32, 64)):
            ch.append(rc(R(b, 4, 64, 1, L)['g'], c[i]['g']))
            ch.append(rc(R(b, 3, 96, 1, L)['g'], c[i]['g']))
        ch.append(rc(c[0]['g'], c[1]['g']))
        ok = all(v['kmin'] > 0 and v['lower'] > 0 for v in c) and all(v <= 0.02 for v in ch)
        P('beta=%g candidate=%s changes=%s' % (b, ok, ' '.join('%.4g' % v for v in ch)))
    if bad:
        for m in bad:
            P('FAILED: ' + m)
        P('JOINT DECISION WITHHELD')
        return 2
    P('all comparisons passed')
    return 0


sys.exit(main())
