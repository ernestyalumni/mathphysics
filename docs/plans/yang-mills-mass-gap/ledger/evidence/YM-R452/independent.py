#!/usr/bin/env python3
"""YM-R452 independent reader: two-sided ordinary transfer interval comparison.

Python >= 3.8, standard library only.  Input: one exact table, rows
    CASE L0 L1 L2 L3 MASK Z
cases A B Z, the five sorted shapes with sides in {1,2}, MASK bit k = twist in
plane 01,02,03,12,13,23 (k = 0..5, least significant first), Z exact
(integer, p/q or finite decimal).  Blank lines, '#' comments and a header line
starting with CASE are ignored.

    python3 -I r452_reader.py TABLE --sha256 HEX > summary.txt 2> diag.txt
    python3 -I r452_reader.py --self-test

stdout: 27 records 'summary CASE POLICY VARIANT SWEEPS NARROWED CUBE_LO PATH
LEG0_LO LEG0_HI ... LEG3_HI'.  stderr: checks, controls, labels, predictions.
Any failed check: 'R452 ABORT: ...' on stderr, exit 2, nothing on stdout.
"""
import argparse
import hashlib
import itertools
import os
import signal
import sys
from fractions import Fraction
from math import isqrt

S = 10 ** 40                       # fixed outward grid, unit 1e-40
OUT = 10 ** 15                     # reported decimals
SWEEP_CAP = 64
CASES = ("A", "B", "Z")
POLICIES = ("scalar", "one", "sectors")
VARIANTS = ("full", "no-backward", "no-charge")
PLANES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
PLANE_BIT = {p: k for k, p in enumerate(PLANES)}
SIDES = (1, 2, 4)
SORTED_SHAPES = sorted({tuple(sorted(s)) for s in itertools.product((1, 2), repeat=4)})
STABILIZERS = {s: [p for p in itertools.permutations(range(4))
                   if p != (0, 1, 2, 3) and all(s[p[a]] == s[a] for a in range(4))]
               for s in SORTED_SHAPES}
CUBE_BASE = (2, 2, 2, 2)
CUBE_DEN = S ** 15                 # path weights 8+4+2+1


class Abort(Exception):
    pass


def die(msg):
    raise Abort(msg)


def log(msg):
    print(msg, file=sys.stderr)


# ---------------------------------------------------------------- directed integers
def cdiv(a, b):                    # ceil(a/b), b > 0
    return -((-a) // b)


def csqrt(n):                      # ceil(sqrt(n)), n >= 0 integer
    r = isqrt(n)
    return r if r * r == n else r + 1


def grid_floor(q):
    return (q.numerator * S) // q.denominator


def grid_ceil(q):
    return cdiv(q.numerator * S, q.denominator)


def dec_floor(num, den):
    q = (num * OUT) // den
    return "%d.%015d" % (q // OUT, q % OUT)


def dec_ceil(num, den):
    q = cdiv(num * OUT, den)
    return "%d.%015d" % (q // OUT, q % OUT)


# ---------------------------------------------------------------- update rules
# Grid integers X represent X/S.  floor(sqrt(y)) = isqrt(floor(y)) and
# ceil(sqrt(y)) = csqrt(ceil(y)) for real y >= 0, so each endpoint below is the
# true real endpoint snapped outward once (no double rounding).

def root_ratio(P, N, M):
    """Enclosure of p*sqrt(n/m):  S*value = sqrt(P^2 N / M)."""
    (pl, ph), (nl, nh), (ml, mh) = P, N, M
    lo = isqrt((pl * pl * nl) // mh) if mh > 0 else None
    hi = csqrt(cdiv(ph * ph * nh, ml)) if ml > 0 else None   # zero lower denominator: no upper
    return lo, hi


def square_ratio(P, Q, N):
    """Enclosure of p^2*n/q^2:  S*value = P^2 N / Q^2."""
    (pl, ph), (ql, qh), (nl, nh) = P, Q, N
    lo = (pl * pl * nl) // (qh * qh) if qh > 0 else None
    hi = cdiv(ph * ph * nh, ql * ql) if ql > 0 else None
    return lo, hi


def mixed_solutions(A, B, C, D):
    """c*b^2 = a^2*d with a=P_i(x), b=P_j(x), c=P_i(D_j x), d=P_j(D_i x)."""
    return (root_ratio(B, C, D),    # a = b*sqrt(c/d)
            root_ratio(A, D, C),    # b = a*sqrt(d/c)
            square_ratio(A, B, D),  # c = a^2*d/b^2
            square_ratio(B, A, C))  # d = c*b^2/a^2


def forward_lower(pl):
    """P' >= max(P, 1 - (1/P - 1)^2/2), increasing in P: use the lower endpoint."""
    if pl <= 0:
        return 0
    coll = (2 * pl * pl * S - S * (S - pl) ** 2) // (2 * pl * pl)
    return max(pl, coll)


def backward_upper(uh):
    """P <= min(U', 1/(1+sqrt(2(1-U')))); lower sqrt endpoint, ceiling quotient."""
    u = min(uh, S)
    r = isqrt(2 * (S - u) * S)          # floor of S*sqrt(2(1-U'))
    return min(u, cdiv(S * S, S + r))


# ---------------------------------------------------------------- table
def permute_mask(mask, newpos):
    out = 0
    for k, (a, b) in enumerate(PLANES):
        if (mask >> k) & 1:
            out |= 1 << PLANE_BIT[tuple(sorted((newpos[a], newpos[b])))]
    return out


def canonical(shape, mask):
    order = sorted(range(4), key=lambda a: (shape[a], a))
    newpos = [0] * 4
    for k, a in enumerate(order):
        newpos[a] = k
    return tuple(shape[a] for a in order), permute_mask(mask, newpos)


def parse_mask(tok):
    m = int(tok, 0) if tok.lower().startswith(("0b", "0x")) else int(tok, 10)
    if not 0 <= m < 64:
        raise ValueError("MASK %r outside 0..63" % tok)
    return m


def load_table(path, sha):
    sha = sha.strip().lower()
    if len(sha) != 64 or any(c not in "0123456789abcdef" for c in sha):
        die("--sha256 must be 64 hexadecimal digits")
    with open(path, "rb") as fh:
        data = fh.read()
    got = hashlib.sha256(data).hexdigest()
    if got != sha:
        die("sha256 mismatch: file %s, expected %s" % (got, sha))
    log("input sha256 %s verified (%d bytes)" % (got, len(data)))
    table, nrows = {}, 0
    for lineno, line in enumerate(data.decode("utf-8").splitlines(), 1):
        tok = line.split("#", 1)[0].split()
        if not tok or tok[0].upper() == "CASE":
            continue
        if len(tok) != 7:
            die("line %d: expected CASE L0 L1 L2 L3 MASK Z" % lineno)
        try:
            case, shape = tok[0], tuple(int(t) for t in tok[1:5])
            mask, z = parse_mask(tok[5]), Fraction(tok[6])
        except (ValueError, ZeroDivisionError) as exc:
            die("line %d: %s" % (lineno, exc))
        if case not in CASES:
            die("line %d: case %r not in A B Z" % (lineno, case))
        if any(L not in (1, 2) for L in shape):
            die("line %d: side outside {1,2}" % lineno)
        key = (case,) + canonical(shape, mask)
        if key in table:
            die("line %d: duplicate canonical row %r" % (lineno, key))
        table[key] = z
        nrows += 1
    missing = [(c, s, m) for c in CASES for s in SORTED_SHAPES for m in range(64)
               if (c, s, m) not in table]
    if missing:
        die("%d required rows missing, first %r" % (len(missing), missing[0]))
    if nrows != 960:
        die("expected the registered 960 rows, read %d" % nrows)
    nchk = 0
    for (case, shape, m), z in table.items():
        for p in STABILIZERS[shape]:
            nchk += 1
            if table[(case, shape, permute_mask(m, p))] != z:
                die("axis-permutation symmetry fails: case %s shape %r mask %d perm %r"
                    % (case, shape, m, p))
    log("table: 960 rows, 3 cases x 5 shapes x 64 masks, %d tie-symmetry checks exact" % nchk)
    return table


# ---------------------------------------------------------------- grid
def doubled(x, i):
    y = list(x)
    y[i] *= 2
    return tuple(y)


class Grid:
    def __init__(self):
        self.edges = [(i, x) for i in range(4) for x in itertools.product(SIDES, repeat=4)
                      if x[i] in (1, 2)]
        self.index = {e: k for k, e in enumerate(self.edges)}
        self.kind = []
        for i, x in self.edges:
            basic = all(x[a] in (1, 2) for a in range(4) if a != i)
            self.kind.append(("exact" if x[i] == 1 else "second") if basic else "free")
        self.mixed = []
        for i, j in itertools.combinations(range(4), 2):
            for x in itertools.product(SIDES, repeat=4):
                if x[i] in (1, 2) and x[j] in (1, 2):
                    self.mixed.append((self.index[(i, x)], self.index[(j, x)],
                                       self.index[(i, doubled(x, j))],
                                       self.index[(j, doubled(x, i))]))
        self.longi = [(k, self.index[(i, doubled(x, i))])
                      for k, (i, x) in enumerate(self.edges) if x[i] == 1]
        self.last = [self.index[(i, tuple(2 if a == i else 4 for a in range(4)))]
                     for i in range(4)]
        self.paths = []
        for perm in itertools.permutations(range(4)):
            legs, x = [], CUBE_BASE
            for ax in perm:
                legs.append(self.index[(ax, x)])
                x = doubled(x, ax)
            self.paths.append(("".join(map(str, perm)), legs))
        if (len(self.edges), len(self.mixed), len(self.longi)) != (216, 216, 108):
            die("internal grid size error")

    def name(self, k):
        i, x = self.edges[k]
        return "P_%d(%s)" % (i, ",".join(map(str, x)))


def sweep(grid, lo, hi, backward, label):
    nlo, nhi = list(lo), list(hi)

    def push(k, l, h):
        if l is not None and l > nlo[k]:
            nlo[k] = l
        if h is not None and h < nhi[k]:
            nhi[k] = h

    for quad in grid.mixed:                     # synchronous: read old lo/hi only
        for k, (l, h) in zip(quad, mixed_solutions(*[(lo[q], hi[q]) for q in quad])):
            push(k, l, h)
    for p, q in grid.longi:
        push(q, forward_lower(lo[p]), None)
        if backward:
            push(p, None, backward_upper(hi[q]))
    for k in range(len(lo)):
        if nlo[k] < lo[k] or nhi[k] > hi[k]:
            die("%s: monotonicity violated at %s" % (label, grid.name(k)))
        if nhi[k] <= 0 or nlo[k] > nhi[k]:
            die("%s: empty or zero interval at %s: [%s, %s] (inconsistent input or faulty update)"
                % (label, grid.name(k), dec_floor(nlo[k], S), dec_ceil(nhi[k], S)))
    return nlo, nhi, (nlo != lo or nhi != hi)


def run(grid, init_lo, init_hi, backward, label):
    lo, hi, sweeps, changed = list(init_lo), list(init_hi), 0, True
    while changed and sweeps < SWEEP_CAP:
        lo, hi, changed = sweep(grid, lo, hi, backward, label)
        sweeps += 1
    narrowed = sum(1 for k in range(len(lo)) if hi[k] - lo[k] < init_hi[k] - init_lo[k])
    best, path = -1, None
    for name, legs in grid.paths:
        num = 1
        for k, e in enumerate(legs):
            num *= lo[e] ** (8 >> k)
        if num > best:                          # first lexicographic maximizer
            best, path = num, name
    return {"ilo": list(init_lo), "ihi": list(init_hi), "lo": lo, "hi": hi,
            "sweeps": sweeps, "narrowed": narrowed, "converged": not changed,
            "cube": best, "path": path}


# ---------------------------------------------------------------- inputs
def electric_mask(i, z):
    others = [a for a in range(4) if a != i]
    m = 0
    for b in range(3):
        if (z >> b) & 1:
            m |= 1 << PLANE_BIT[tuple(sorted((i, others[b])))]
    return m


def F(a, b):
    if a == 0:
        return Fraction(0)
    return max(Fraction(0), b * b - (a * a - b) ** 2 / 2, b ** 3 / (a * a))


def block_bounds(blocks, total, where):
    lower = upper = Fraction(0)
    for a, b in blocks:
        if a < 0 or b < 0 or b > a * a:
            die("%s: electric block A_e=%s B_e=%s violates 0 <= B_e <= A_e^2" % (where, a, b))
        lower += F(a, b)
        upper += b * b
    return lower / (total * total), upper / (total * total)


def case_inputs(table, case, grid):
    def Z(x, m):
        return table[(case,) + canonical(x, m)]

    exact, second = {}, {}
    for k, (i, x) in enumerate(grid.edges):
        where = "case %s %s" % (case, grid.name(k))
        if grid.kind[k] == "exact":
            z0, z1 = Z(x, 0), Z(doubled(x, i), 0)
            if z0 <= 0 or z1 <= 0:
                die("%s: nonpositive untwisted Z" % where)
            p = z1 / (z0 * z0)
            if not 0 < p <= 1:
                die("%s: exact basic ratio %s outside (0,1]" % (where, p))
            exact[k] = p
        elif grid.kind[k] == "second":
            xt = tuple(1 if a == i else x[a] for a in range(4))
            A = [Z(xt, electric_mask(i, z)) for z in range(8)]
            B = [Z(x, electric_mask(i, z)) for z in range(8)]
            if A[0] <= 0 or B[0] <= 0:
                die("%s: nonpositive untwisted Z" % where)
            cuts = [block_bounds([((A[0] + A[z]) / 2, (B[0] + B[z]) / 2),
                                  ((A[0] - A[z]) / 2, (B[0] - B[z]) / 2)], B[0], where)
                    for z in range(1, 8)]
            sec = [(sum((-1) ** bin(e & z).count("1") * A[z] for z in range(8)) / 8,
                    sum((-1) ** bin(e & z).count("1") * B[z] for z in range(8)) / 8)
                   for e in range(8)]
            second[k] = {"scalar": block_bounds([(A[0], B[0])], B[0], where),
                         "one": (max(c[0] for c in cuts), min(c[1] for c in cuts)),
                         "sectors": block_bounds(sec, B[0], where)}
            for pol, (l, u) in second[k].items():
                if not (0 <= l <= u <= 1 and u > 0):
                    die("%s %s: initial exact interval [%s, %s] invalid" % (where, pol, l, u))
    return exact, second


def initial(grid, exact, second, policy, variant):
    lo, hi = [], []
    for k in range(len(grid.edges)):
        if grid.kind[k] == "exact":
            lo.append(grid_floor(exact[k]))
            hi.append(grid_ceil(exact[k]))
        elif grid.kind[k] == "second":
            l, u = second[k][policy]
            lo.append(grid_floor(l))
            hi.append(S if variant == "no-charge" else grid_ceil(u))
        else:
            lo.append(0)
            hi.append(S)
        if not 0 <= lo[-1] <= hi[-1] <= S or hi[-1] <= 0:
            die("initial interval invalid at %s" % grid.name(k))
    return lo, hi


# ---------------------------------------------------------------- controls
MOCKS = (
    ("three-term", ((1, (1, 1, 1, 1)), (2, (2, 1, 3, 1)), (1, (3, 2, 1, 2)))),
    ("gapped", ((3, (1, 1, 1, 1)), (1, (6, 6, 6, 6)))),
    ("anisotropic", ((1, (5, 1, 1, 1)), (1, (1, 5, 1, 1)), (1, (1, 1, 5, 1)),
                     (1, (1, 1, 1, 5)), (4, (2, 2, 2, 2)))),
    ("trivial", ((1, (1, 1, 1, 1)),)),
)


def control_mixed():
    a, b, c, d = Fraction(4, 5), Fraction(9, 10), Fraction(16, 27), Fraction(3, 4)
    if c * b * b != a * a * d:
        die("mixed control is not exactly compatible")
    truth = (a, b, c, d)
    snapped = [(grid_floor(v), grid_ceil(v)) for v in truth]
    names = ("P_i(x)", "P_j(x)", "P_i(D_j x)", "P_j(D_i x)")
    for name, v, (lo, hi) in zip(names, truth, mixed_solutions(*snapped)):
        if lo is None or hi is None or not Fraction(lo, S) <= v <= Fraction(hi, S):
            die("mixed control: solution for %s does not enclose %s" % (name, v))
        log("control mixed %s = %s: enclosed, width %d grid units" % (name, v, hi - lo))
    lo, hi = root_ratio(snapped[1], snapped[2], (0, snapped[3][1]))
    if hi is not None or lo is None or Fraction(lo, S) > a:
        die("mixed control: zero lower denominator handling")
    log("control mixed zero-lower-denominator: no upper, valid lower")


def control_longitudinal(grid):
    P, Pp = Fraction(4, 5), Fraction(31, 32)
    if max(P, 1 - (1 / P - 1) ** 2 / 2) != Pp:
        die("longitudinal control arithmetic")
    p_pt, pp_pt = grid_floor(P), grid_floor(Pp)
    if p_pt != grid_ceil(P) or pp_pt != grid_ceil(Pp):
        die("longitudinal control values not on grid")
    n = len(grid.edges)
    for p, q in grid.longi:
        lo, hi = [0] * n, [S] * n
        lo[p] = hi[p] = p_pt
        lo2, _, _ = sweep(grid, lo, hi, True, "longitudinal control")
        if lo2[q] != pp_pt:
            die("forward control fails at %s" % grid.name(q))
        lo, hi = [0] * n, [S] * n
        hi[q] = pp_pt
        _, hi2, _ = sweep(grid, lo, hi, True, "longitudinal control")
        if hi2[p] != p_pt:
            die("inverse control fails at %s" % grid.name(p))
    log("control longitudinal: 4 directions x 27 transverse boxes, forward attains 31/32 "
        "from 4/5 and inverse attains 4/5 from 31/32 exactly")


def control_mocks(grid):
    n = len(grid.edges)
    for name, terms in MOCKS:
        def Z(x):
            tot = 0
            for c, lam in terms:
                v = c
                for m in range(4):
                    v *= lam[m] ** x[m]
                tot += v
            return tot
        truth = [Fraction(Z(doubled(x, i)), Z(x) ** 2) for i, x in grid.edges]
        if any(not 0 < t <= 1 for t in truth):
            die("mock %s infeasible" % name)
        for a, b, c, d in grid.mixed:
            if truth[c] * truth[b] ** 2 != truth[a] ** 2 * truth[d]:
                die("mock %s violates the mixed identity" % name)
        for p, q in grid.longi:
            if truth[q] < max(truth[p], 1 - (1 / truth[p] - 1) ** 2 / 2):
                die("mock %s violates the collision inequality" % name)
        info = []
        for variant in VARIANTS:
            lo, hi = [], []
            for k in range(n):
                if grid.kind[k] == "exact":
                    lo.append(grid_floor(truth[k]))
                    hi.append(grid_ceil(truth[k]))
                elif grid.kind[k] == "second":
                    lo.append(0)
                    hi.append(S if variant == "no-charge" else grid_ceil(truth[k]))
                else:
                    lo.append(0)
                    hi.append(S)
            r = run(grid, lo, hi, variant != "no-backward", "mock %s %s" % (name, variant))
            for k in range(n):
                if not Fraction(r["lo"][k], S) <= truth[k] <= Fraction(r["hi"][k], S):
                    die("mock %s %s: %s loses the exact value" % (name, variant, grid.name(k)))
            ones = sum(1 for k in range(n) if r["lo"][k] == S)
            info.append("%s:%d sweeps,%d narrowed,%d at one" % (variant, r["sweeps"], r["narrowed"], ones))
        log("control mock %s: all 216 enclosures valid (%s)" % (name, "; ".join(info)))


def run_controls(grid):
    control_mixed()
    control_longitudinal(grid)
    control_mocks(grid)
    log("controls PASS")


# ---------------------------------------------------------------- reporting
def exp_bracket():
    x, term, s, partial = Fraction(1, 45), Fraction(1), Fraction(1), []
    for k in range(1, 40):
        term = term * (-x) / k
        s += term
        partial.append(s)
    return min(partial[-1], partial[-2]), max(partial[-1], partial[-2])


def leg_label(lo, hi, thr):
    if Fraction(lo, S) >= thr[1]:
        return "CERTIFIES"
    if Fraction(hi, S) < thr[0]:
        return "EXCLUDES"
    return "INCONCLUSIVE"


def check_nested(grid, inner, outer, what):
    for stage in (("ilo", "ihi"), ("lo", "hi")):
        l, h = stage
        for k in range(len(grid.edges)):
            if inner[l][k] < outer[l][k] or inner[h][k] > outer[h][k]:
                die("nesting check failed (%s, %s) at %s" % (what, l, grid.name(k)))


def report(grid, results, thr):
    for c in CASES:
        for v in VARIANTS:
            check_nested(grid, results[(c, "sectors", v)], results[(c, "one", v)], "%s %s sectors<=one" % (c, v))
            check_nested(grid, results[(c, "one", v)], results[(c, "scalar", v)], "%s %s one<=scalar" % (c, v))
            check_nested(grid, results[(c, "sectors", v)], results[(c, "scalar", v)], "%s %s sectors<=scalar" % (c, v))
        for p in POLICIES:
            check_nested(grid, results[(c, p, "full")], results[(c, p, "no-backward")], "%s %s full<=no-backward" % (c, p))
            check_nested(grid, results[(c, p, "full")], results[(c, p, "no-charge")], "%s %s full<=no-charge" % (c, p))
    log("nesting checks PASS (initial and final): sectors <= one <= scalar; full <= no-backward, no-charge")
    log("threshold e^(-1/45) bracket [%s, %s]" % (dec_floor(thr[0].numerator, thr[0].denominator),
                                                  dec_ceil(thr[1].numerator, thr[1].denominator)))
    records = []
    for c in CASES:
        for p in POLICIES:
            for v in VARIANTS:
                r = results[(c, p, v)]
                f = ["summary", c, p, v, str(r["sweeps"]), str(r["narrowed"]),
                     dec_floor(r["cube"], CUBE_DEN), r["path"]]
                labels = []
                for e in grid.last:
                    f += [dec_floor(r["lo"][e], S), dec_ceil(r["hi"][e], S)]
                    labels.append(leg_label(r["lo"][e], r["hi"][e], thr))
                records.append(" ".join(f))
                cube_label = "CERTIFIES" if Fraction(r["cube"], CUBE_DEN) >= thr[1] else "INCONCLUSIVE"
                log("label %s %s %s converged=%s cube=%s last-legs=%s" % (
                    c, p, v, "yes" if r["converged"] else "NO(cap 64)", cube_label, ",".join(labels)))
    ok = True
    for p in POLICIES:
        for v in VARIANTS:
            r = results[("Z", p, v)]
            legs = dict(grid.paths)[r["path"]]
            if r["cube"] != CUBE_DEN or any(r["lo"][e] != S or r["hi"][e] != S for e in legs + grid.last):
                ok = False
    log("prediction Z exactly one (cube lower, selected path legs, final directional edges): %s"
        % ("PASS" if ok else "FAIL"))
    for p in POLICIES:
        full, nc = results[("A", p, "full")], results[("A", p, "no-charge")]
        gained = sum(1 for k in range(len(grid.edges)) if grid.kind[k] == "second" and full["ihi"][k] < S)
        narrowed = sum(1 for k in range(len(grid.edges)) if grid.kind[k] == "free"
                       and full["hi"][k] - full["lo"][k] < full["ihi"][k] - full["ilo"][k])
        vs_nc = sum(1 for k in range(len(grid.edges)) if grid.kind[k] == "free"
                    and full["hi"][k] - full["lo"][k] < nc["hi"][k] - nc["lo"][k])
        log("prediction A %s full: %d nontrivial basic charge uppers, %d nonbasic edges narrowed "
            "(%d narrower than no-charge): %s" % (p, gained, narrowed, vs_nc,
                                                  "PASS" if gained and narrowed else "FAIL"))
    return records


def limit_resources():
    try:
        os.nice(19)
    except (AttributeError, OSError):
        pass
    try:
        import resource
        cap = 1 << 30
        _, hard = resource.getrlimit(resource.RLIMIT_AS)
        soft = cap if hard == resource.RLIM_INFINITY else min(cap, hard)
        resource.setrlimit(resource.RLIMIT_AS, (soft, hard))
    except (ImportError, ValueError, OSError):
        pass
    if hasattr(signal, "SIGALRM"):
        def _alarm(signum, frame):
            raise Abort("wall-clock limit of 600 s reached")
        signal.signal(signal.SIGALRM, _alarm)
        signal.alarm(600)


def main(argv=None):
    ap = argparse.ArgumentParser(description="YM-R452 independent two-sided interval reader")
    ap.add_argument("table", nargs="?")
    ap.add_argument("--sha256")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args(argv)
    limit_resources()
    try:
        grid = Grid()
        run_controls(grid)
        if args.self_test:
            return 0
        if not args.table or not args.sha256:
            ap.error("TABLE and --sha256 are required")
        table = load_table(args.table, args.sha256)
        results = {}
        for c in CASES:
            exact, second = case_inputs(table, c, grid)
            for p in POLICIES:
                for v in VARIANTS:
                    lo, hi = initial(grid, exact, second, p, v)
                    results[(c, p, v)] = run(grid, lo, hi, v != "no-backward", "%s %s %s" % (c, p, v))
        records = report(grid, results, exp_bracket())
    except Abort as exc:
        print("R452 ABORT: %s" % exc, file=sys.stderr)
        return 2
    sys.stdout.write("\n".join(records) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
