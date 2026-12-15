import sys, json, math, os
BETAS = (.1, .6, 1.2, 1.4, 1.6, 2.0); DS = (9, 16); LS = (2, 4, 8, 16, 32, 64)
HDR = "beta,ell,D,L,e,o,o2,o3,asym,leak,min_eig,h,v,loss"
KEYS = ("b", "D", "L", "log_total", "log_scale", "spec", "asym", "kmin")

def ck(c, m):
    if not c: raise ValueError(m)

def num(x):
    ck(isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x), "bad number %r" % (x,))
    return float(x)

def integer(x):
    v = num(x); ck(v == int(v), "non-integer"); return int(v)

def bad(c): raise ValueError("non-finite JSON constant " + c)

def rd(s): return open(s).read() if os.path.isfile(s) else s

def il(l, x):  # modified spherical Bessel i_l by its power series
    return x ** l * sum((x * x / 2) ** k / (math.factorial(k) * math.prod(range(2 * l + 2 * k + 1, 0, -2))) for k in range(40))

def fmin(b):  # min over [-1,1] of sum_{l<=3} (2l+1) i_l(b) P_l(t): endpoints + interior stationary points
    c = [(2 * l + 1) * il(l, b) for l in range(4)]
    f = lambda t: c[0] + c[1] * t + c[2] * (1.5 * t * t - .5) + c[3] * (2.5 * t ** 3 - 1.5 * t)
    A, B, C = 7.5 * c[3], 3 * c[2], c[1] - 1.5 * c[3]
    d = B * B - 4 * A * C
    ts = [-1.0, 1.0] + ([(-B + s * math.sqrt(d)) / (2 * A) for s in (-1, 1)] if d >= 0 else [])
    return min(f(t) for t in ts if -1 <= t <= 1)

def load(text):
    cells = {}
    for ln in text.splitlines():
        if not ln.strip(): continue
        o = json.loads(ln, parse_constant=bad)
        ck(isinstance(o, dict) and all(k in o for k in KEYS), "bad record")
        b, D, L = num(o["b"]), integer(o["D"]), integer(o["L"])
        bs = [x for x in BETAS if abs(x - b) < 1e-9]
        ck(bs and D in DS and L in LS, "cell out of range")
        key = (bs[0], D, L); ck(key not in cells, "duplicate cell")
        ck(isinstance(o["spec"], list) and len(o["spec"]) >= 2, "bad spec")
        lt, ls, asym, km = (num(o[k]) for k in ("log_total", "log_scale", "asym", "kmin"))
        ck(asym >= 0, "negative asym")
        cells[key] = ([num(x) for x in o["spec"]], lt, ls, asym, km)
    ck(len(cells) == 72, "need exactly 72 unique cells")
    return cells

def main():
    ck(len(sys.argv) == 3, "usage: prog JSONLINES CSV")
    cells = load(rd(sys.argv[1])); res = {}; fm = {b: fmin(b) for b in BETAS}
    for (b, D, L), (sp, lt, ls, asym, km) in sorted(cells.items()):
        ck(abs(km - fm[b]) <= 1e-7 * (1 + abs(fm[b])), "kmin disagrees with kernel")
        ck(asym <= 1e-8, "asymmetry > 1e-8")
        r = sorted((abs(s) * math.exp(ls - lt / 2) for s in sp), reverse=True)
        s2 = sum(x * x for x in r)
        ck(s2 <= 1 + 1e-9, "sum r^2 > 1+1e-9")
        ck(km < 0 or min(sp) / max(map(abs, sp)) >= -1e-8, "negative eigenvalue with kmin>=0")
        ck(r[1] > 0, "r1 = 0")
        if L == 2: ck(abs(1 - s2) <= 1e-9, "missing fraction at L=2")
        s0, _, l0, _, _ = cells[(b, D, 2)]  # independent log Tr(T_2^L) from raw L=2 eigenvalues
        m = max(map(abs, s0))
        tot = L * (l0 + math.log(m)) + math.log(sum((abs(s) / m) ** L for s in s0))
        ck(abs(tot - lt) <= 1e-8, "log_total mismatch")
        d = max(0.0, 1 - s2); r0, r1 = r[0], r[1]; sd = math.sqrt(d)
        res[(b, D, L)] = (d, math.log(r0 / r1), max(0.0, math.log(r0 / math.hypot(r1, sd))),
                          math.log(math.hypot(r0, sd) / r1), sum(x ** 4 for x in r), r, lt)
    for b in BETAS:
        a, c = res[(b, 9, 2)], res[(b, 16, 2)]
        ck(len(a[5]) == len(c[5]) and max(abs(x - y) for x, y in zip(a[5], c[5])) <= 1e-8
           and abs(a[6] - c[6]) <= 1e-8, "D dependence at L=2")
    lines = [l.strip() for l in rd(sys.argv[2]).splitlines() if l.strip()]
    ck(lines and lines[0] == HDR, "bad CSV header")
    seen = set()
    for l in lines[1:]:
        f = l.split(","); ck(len(f) == 14, "bad CSV row")
        be, ell, D, L = (float(x) for x in f[:4])
        if ell == 3 and L == 2:
            e, o = float(f[4]), float(f[5])
            ck(math.isfinite(e) and math.isfinite(o) and e > 0 and o > 0, "bad e/o in prior data")
            for b in BETAS:
                if abs(be - b) < 1e-9 and (b, D, 2) in res:
                    ck(abs(res[(b, D, 2)][1] - math.log(e / o)) <= 2e-8, "odd gap disagrees with prior data")
                    seen.add(b)
    ck(len(seen) == len(BETAS), "prior ell=3 L=2 data missing for some beta")
    g = lambda b, L: res[(b, 16, L)]
    S = (g(.1, 4)[2] > 0 and g(.1, 4)[0] < .01,
         g(2.0, 32)[2] == 0 or g(2.0, 32)[0] > .1,
         g(1.4, 32)[2] == 0 or g(1.4, 32)[3] - g(1.4, 32)[2] > .05)
    for (b, D, L), v in sorted(res.items()):
        print("%.12g" % b, D, L, *("%.12g" % x for x in v[:5]))
    for i, v in enumerate(S): print("S%d" % (i + 1), "PASS" if v else "FAIL")
    for b in BETAS:
        for D in DS:
            print("widths", "%.12g" % b, D, ",".join(str(L) for L in LS if res[(b, D, L)][2] > 0) or "none")

try:
    main()
except Exception as ex:
    sys.stderr.write("REJECT: %s: %s\n" % (type(ex).__name__, ex)); sys.exit(1)