"""YM-R428c B. Restore all scales before accounting for discarded spectral mass."""
import csv
import json
import math
import sys
from itertools import product, zip_longest

BETAS = (.6, 1.2, 1.4, 1.5, 1.6, 2.)
RADII = (3, 4)
CAPS = (32, 64, 96)
WIDTHS = (2, 4, 8, 16, 32, 64)
CELLS = set(product(BETAS, RADII, CAPS, (0, 1), WIDTHS))
REPLAY = {(1.4, 3, 32, 1, L) for L in WIDTHS}
EPS = 1.e-8
DIAG = "asym normerr gramerr isoerr roterr parerr".split()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def report(*args):
    print(*args, file=sys.stderr)


def read(path, expected):
    seen = {}
    with open(path) as f:
        for line in f:
            r = json.loads(line)
            key = tuple(r[i] for i in ("beta", "ell", "D", "j", "L"))
            require(key in expected and key not in seen, ("grid", key))
            beta, ell, D, j, L = key
            s = (ell+1)**2 if L == 2 else D
            require(r["s"] == s, "bond dimension")
            require(all(0 <= r[i] <= EPS for i in DIAG), "invariance")
            require(all(math.isfinite(r[i]) for i in ("kmin", "log_scale")), "input scale")
            sectors = set()
            pairs = []
            signed_dim = 0
            for J, parity, vs in r["blocks"]:
                require((J, parity) not in sectors and vs, "multiplicity block")
                require(type(J) is int and J >= 0 and parity in (-1, 1), "irrep")
                require(all(math.isfinite(v) for v in vs), "eigenvalue")
                sectors.add((J, parity))
                signed_dim += parity*(2*J+1)*len(vs)
                pairs.extend((abs(v), J, parity, v) for v in vs for _ in range(2*J+1))
            require(len(pairs) == s*s, "multiplicity")
            require(signed_dim >= 0 and math.isqrt(signed_dim)**2 == signed_dim and
                    (s-math.isqrt(signed_dim)) % 2 == 0, "parity")
            pairs.sort(reverse=True)
            hi = pairs[0][0]
            require(hi >= pairs[1][0] > 0, "zero edge")
            low = min(v[-1] for v in pairs)
            require(r["kmin"] < 0 or low >= -EPS*hi, "positivity")
            # Store scale relative to the leading singular value for stable exponentiation.
            unit = [v[0]/hi for v in pairs]
            top = tuple(q[1:3] for q in pairs[:2])
            seen[key] = (r["log_scale"]+math.log(hi), unit, top,
                         r["kmin"], low/hi, max(r[d] for d in DIAG))
    require(set(seen) == expected, "incomplete grid")
    return seen


def analyze(data):
    result = {}
    for k, (scale, u, top, minimum, minratio, err) in data.items():
        L = k[-1]
        a, v = data[k[:-1]+(2,)][:2]
        log_s = L*a + math.log(math.fsum(x**L for x in v))
        log_c = 2*scale + math.log(math.fsum(x*x for x in u))
        delta = log_c-log_s
        lost = -math.expm1(delta)
        require(lost >= -EPS and (L != 2 or lost <= EPS), ("mass", k, lost))
        lost = max(0., lost)
        r0 = math.exp(scale-log_s/2)
        r1 = r0*u[1]
        gap = -math.log(u[1])
        lo = max(0., math.log(r0/math.sqrt(r1*r1+lost)))
        up = math.log(math.sqrt(r0*r0+lost)/r1)
        p = r0**4*math.fsum(x**4 for x in u)
        cap = min(1., p+lost*(2*r0*r0+lost))
        require(lo-EPS <= gap <= up+EPS and p <= cap+EPS, ("enclosure", k))
        result[k] = dict(g=gap, lost=lost, lower=lo, upper=up, floor=p,
                         log_retained=delta, log_S=log_s, log_C=log_c,
                         purity_ceiling=cap, r0=r0, r1=r1, kmin=minimum,
                         min_eig_over_radius=minratio, err=err,
                         J0=top[0][0], parity0=top[0][1], J1=top[1][0], parity1=top[1][1])
    return result


def check_envelope(data, res):
    # One full spectrum dominates every ordered compressed singular spectrum.
    # Check compatibility for all positions, including zero-padded tails.
    worst = 0.
    for beta, ell, L in product(BETAS, RADII, WIDTHS):
        keys = [(beta, ell, d, j, L) for d, j in product(CAPS, (0, 1))]
        vects = [[(x*res[k]["r0"])**2 for x in data[k][1]] for k in keys]
        envelope = [max(a) for a in zip_longest(*vects, fillvalue=0.)]
        s = math.fsum(envelope)
        worst = max(worst, s-1.)
        require(s <= 1+EPS, ("full mass envelope", beta, ell, L, s))
        for k, w in zip(keys, vects):
            require(all(x <= y+res[k]["lost"]+EPS for x, y in
                        zip_longest(envelope, w, fillvalue=0.)), ("interlace", k))
            require(abs(res[k]["log_S"]-res[keys[0]]["log_S"]) < EPS, "rotation")
    report("envelope excess", worst)


def main():
    src3, src4, replay, prior_hot, prior_gaps = sys.argv[1:]
    data = read(src3, {k for k in CELLS if k[1] == 3})
    data.update(read(src4, {k for k in CELLS if k[1] == 4}))
    ans = analyze(data)
    check_envelope(data, ans)
    replica = analyze(read(replay, REPLAY))
    for k in sorted(replica):
        diffs = [abs(ans[k][i]-replica[k][i]) for i in ("g", "lost")]
        report("replay", k[-1], *diffs)
        require(k[-1] > 8 or max(diffs) <= 1.e-6, "repeat")
    with open(prior_hot) as f:
        old = {float(v["beta"]): math.log(float(v["e"])/float(v["o"]))
               for v in csv.DictReader(f) if (int(v["ell"]), int(v["D"]), int(v["L"])) == (3, 16, 2)}
    diffs = [abs(a["g"]-old[b]) for (b, e, d, j, L), a in ans.items()
             if e == 3 and L == 2 and b in old]
    require(diffs and max(diffs) <= 2.e-7, "previous spectrum")
    report("prior", len(diffs), max(diffs))
    with open(prior_gaps) as f:
        ref, = [float(gz) for b, L, n, gx, gz, split in csv.reader(f)
                if (float(b), int(L), int(n)) == (1.4, 4, 4)]
    d1 = abs(ans[1.4, 3, 96, 1, 4]["g"]/ref - 1)
    d2 = ans[2., 4, 96, 1, 32]["lost"]
    d3 = [ans[1.4, 4, 64, j, 4]["log_retained"] for j in (0, 1)]
    last = {}
    for k in sorted({v[:-1] for v in CELLS}):
        past = [L for L in WIDTHS if ans[k+(L,)]["lower"] > 0]
        last[k] = max(past, default=0)
        report("passing", *k, *past)
    d4 = last[1.4, 4, 96, 1]
    report("B1", d1, d1 < .05, "B2", d2, d2 > .9, "B3", d3, d3[1] >= d3[0],
           "B4", d4, 0 < d4 < 64)
    for ell, L in product(RADII, WIDTHS[1:]):
        changes = [ans[b, ell, d, 1, L]["log_retained"]-ans[b, ell, d, 0, L]["log_retained"]
                   for b, d in product(BETAS, CAPS)]
        report("j1 improves", ell, L, sum(y > 0 for y in changes), "of", len(changes),
               "log retained change range", min(changes), max(changes))
    for b in BETAS:
        def gap(ell, d, w):
            return ans[b, ell, d, 1, w]["g"]
        changes = []
        trial = True
        for w in (32, 64):
            a = ans[b, 4, 96, 1, w]
            trial = trial and min(a["kmin"], a["lower"]) > 0
            for ell, d in ((4, 64), (3, 96)):
                changes.append(abs(gap(ell, d, w)/a["g"]-1) if a["g"] else math.inf)
        changes.append(abs(gap(4, 96, 32)/gap(4, 96, 64)-1) if gap(4, 96, 64) else math.inf)
        report("candidate", b, trial and max(changes) <= .02, *changes)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["beta", "ell", "D", "j", "L", *next(iter(ans.values()))])
    for k in sorted(ans):
        out.writerow([*k, *ans[k].values()])


if __name__ == "__main__":
    main()
