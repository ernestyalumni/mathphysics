#!/usr/bin/env python3
"""Independent exact comparator for the grouped electric-sector partition bound.

Input (one path): whitespace rows   CASE L0 L1 L2 L3 MASK Z
  cases A, B, Z; the five sorted side tuples over {1, 2}; MASK 0..63 with bit k
  <-> twist plane 01,02,03,12,13,23 (k = 0..5, least significant first); Z a
  positive integer partition function.  Blank lines, '#' comments and one
  leading header line beginning with CASE are skipped.
stdout, every lower endpoint rounded down to 15 decimals:
  base  CASE x0 x1 x2 x3 i SCALAR ONE SECTORS     (x lexicographic, i with x_i = 1)
  final CASE POLICY CUBE LEG0 LEG1 LEG2 LEG3     (POLICY scalar, one, sectors)
stderr: SPECIAL inputs, DECISION lines, CONTROL / GAIN / INTERP / THRESHOLD /
  DOMINANCE / PREDICTION lines, SIDE records (seam, collision-baseline).
Exit: 0 all controls pass; 1 a control failed (records kept); 2 fatal input.

Derivation (exact Fractions, no floating point anywhere):
* Orientation.  A box x is read from its sorted representative L through the
  stable axis map pi: axis a of x goes to the first unused axis k of L with
  L[k] == x[a].  A plane (a, b) of x is the plane (pi a, pi b) of L.
* Only zero magnetic twist is used.  For time direction i the electric twist z
  in F_2^3 runs over the spatial axes of x in increasing order (bit k <-> k-th
  spatial axis) and sets the planes (i, nu).  Z_z(t) = Tr(S^z T^t); sector
  traces A_e = 2^-3 sum_z (-1)^{e.z} Z_z(t), and B_e likewise at period 2t.
* Block endpoint F(a, b) = max{0, b^2 - (a^2 - b)^2/2, b^3/a^2}, F(0, 0) = 0,
  valid only if 0 <= b <= a^2 (else the case is rejected).  The purity
  endpoint is sum F / B^2.  scalar: one block; one: best of the seven
  two-block splits (Z_0 +- Z_z)/2; sectors: all eight blocks.
* Purity P_j(z) = Z(D_j z) / Z(z)^2, with D_j doubling side j, on the grid
  {1,2,4}^4 with z_j in {1, 2}.  The value is exact for z in {1,2}^4 with
  z_j = 1.  For z in {1,2}^4 with z_j = 2 it is the policy endpoint of the
  transition from z with side j = 1.
  Same axis:   P_j(z) >= S(P_j(z with side j halved)),
               S(p) = max{0, 1 - (1/p - 1)^2/2, p} and S(0) = 0.
  Cross axis:  P_j(z) = P_i(D_j y) P_j(y)^2 / P_i(y)^2 (i != j, y = z with
               side i halved).  P_i(y) is the exact value when known and is
               otherwise replaced by its bound 1.
  The rules are iterated to the least fixed point.  Every newly certified
  lower endpoint is rounded down to the 10^-50 grid; exact data are never
  rounded.
* LEGi is P_i(4444 with side i = 2).  CUBE is the best, over the 24 orders s,
  of prod_k P_{s_k}(x_{k-1})^(2^(4-k)) from 2222: a lower endpoint for
  Z(4444)/Z(2222)^16, which is at most every last-leg purity.
* Threshold: directional cost <= 1/45, i.e. P >= exp(-1/45), decided by an
  exact rational alternating-series bracket and never by a float log.
"""

import sys
from collections import Counter
from fractions import Fraction
from itertools import permutations, product

PLANES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
PLANE_BIT = {p: k for k, p in enumerate(PLANES)}
CASES = ("A", "B", "Z")
POLICIES = ("scalar", "one", "sectors")
BASIC = tuple(product((1, 2), repeat=4))            # tuple lexicographic order
CLASSES = frozenset(tuple(sorted(s)) for s in BASIC)
GRID = 10 ** 50                                     # internal downward grid
SHOW = 10 ** 15                                     # displayed downward grid
ZERO, ONE = Fraction(0), Fraction(1)
COST = Fraction(1, 45)
CONTROLS = []


class Invalid(Exception):
    """The data of one case contradict an assumption of the derivation."""


def note(*parts):
    print(*parts, file=sys.stderr)


def fatal(message):
    note("FATAL", message)
    sys.exit(2)


def control(name, ok, detail=""):
    CONTROLS.append((name, bool(ok)))
    note("CONTROL", name, "PASS" if ok else "FAIL", detail)


def floor_grid(x):
    if x < 0:
        raise Invalid(f"negative lower endpoint {x}")
    return Fraction(x.numerator * GRID // x.denominator, GRID)


def show(x):
    n = x.numerator * SHOW // x.denominator
    q, r = divmod(n, SHOW)
    return f"{q}.{r:015d}"


def dbl(z, j):
    return z[:j] + (2 * z[j],) + z[j + 1:]


def hlv(z, j):
    return z[:j] + (z[j] // 2,) + z[j + 1:]


def volume(z):
    return z[0] * z[1] * z[2] * z[3]


def parity(n):
    return bin(n).count("1") & 1


def label(z):
    return "".join(map(str, z))


def axes(i, z):
    spatial = [v for v in range(4) if v != i]
    return "+".join(str(spatial[k]) for k in range(3) if z >> k & 1)


NODES = sorted(((j, z) for z in product((1, 2, 4), repeat=4)
                for j in range(4) if z[j] <= 2),
               key=lambda n: (volume(dbl(n[1], n[0])), n))
LEG_NODES = [(i, tuple(2 if a == i else 4 for a in range(4))) for i in range(4)]


# ------------------------------------------------------------------ input

def read_table(path):
    table, first = {}, True
    with open(path, "r", encoding="utf-8") as fh:
        for ln, line in enumerate(fh, 1):
            text = line.split("#", 1)[0].strip()
            if not text:
                continue
            tok = text.split()
            if first and tok[0].upper() == "CASE":
                note(f"SPECIAL header skipped at line {ln}")
                first = False
                continue
            first = False
            if len(tok) != 7:
                fatal(f"line {ln}: expected 7 fields, found {len(tok)}")
            try:
                side = tuple(int(v) for v in tok[1:5])
                mask, value = int(tok[5]), int(tok[6])
            except ValueError:
                fatal(f"line {ln}: non-integer field")
            key = (tok[0], side, mask)
            if key in table:
                fatal(f"line {ln}: duplicate row {key}")
            table[key] = value
    return table


def validate(table):
    if {k[0] for k in table} != set(CASES):
        fatal("cases must be exactly A, B, Z")
    rep = {}
    for _, side, mask in table:
        if not 0 <= mask < 64:
            fatal(f"mask {mask} out of range")
        cls = tuple(sorted(side))
        if cls not in CLASSES:
            fatal(f"side tuple {side} not over {{1, 2}}")
        if list(side) not in (sorted(side), sorted(side, reverse=True)):
            fatal(f"side tuple {side} is not sorted")
        if rep.setdefault(cls, side) != side:
            fatal(f"two representatives {rep[cls]} and {side} of one class")
    if set(rep) != CLASSES:
        fatal("missing shape classes")
    missing = [(c, s, m) for c in CASES for s in rep.values() for m in range(64)
               if (c, s, m) not in table]
    if missing or len(table) != 960:
        fatal(f"expected 960 rows, read {len(table)}; first missing {missing[:1]}")
    nonpositive = [k for k, v in table.items() if v <= 0]
    if nonpositive:
        fatal(f"non-positive partition value at {nonpositive[0]}")
    control("input-structure", True, "960 positive rows, 3 cases x 5 classes x 64 masks")
    return rep


# ------------------------------------------------------------ orientation

def orientation(rep, x):
    shape = rep[tuple(sorted(x))]
    used, pi = [False] * 4, []
    for a in range(4):
        k = next(k for k in range(4) if not used[k] and shape[k] == x[a])
        used[k] = True
        pi.append(k)
    return shape, tuple(pi)


def carry_mask(mask, pi):
    out = 0
    for k, (a, b) in enumerate(PLANES):
        if mask >> k & 1:
            out |= 1 << PLANE_BIT[tuple(sorted((pi[a], pi[b])))]
    return out


def electric_mask(i, z):
    spatial = [v for v in range(4) if v != i]
    out = 0
    for k, v in enumerate(spatial):
        if z >> k & 1:
            out |= 1 << PLANE_BIT[tuple(sorted((i, v)))]
    return out


def partition(table, rep, case, x, mask=0):
    shape, pi = orientation(rep, x)
    return table[(case, shape, carry_mask(mask, pi))]


def symmetry_control(table, rep):
    bad = []
    for case in CASES:
        for shape in rep.values():
            for rho in permutations(range(4)):
                if all(shape[rho[a]] == shape[a] for a in range(4)):
                    bad += [(case, shape, rho, m) for m in range(64)
                            if table[(case, shape, m)]
                            != table[(case, shape, carry_mask(m, rho))]]
    control("axis-permutation-invariance", not bad,
            f"{len(bad)} violations" + (f"; first {bad[0]}" if bad
                                        else "; representative orientation immaterial"))


def electric_control(rep):
    bad = []
    for x in BASIC:
        _, pi = orientation(rep, x)
        for i in range(4):
            seen = set()
            for z in range(8):
                m = carry_mask(electric_mask(i, z), pi)
                seen.add(m)
                if any(m >> k & 1 and pi[i] not in PLANES[k] for k in range(6)):
                    bad.append((label(x), i, z))
            if len(seen) != 8:
                bad.append((label(x), i, "masks not distinct"))
    control("electric-bits-only", not bad, f"{len(bad)} problems")


# ---------------------------------------------------------------- bounds

def block(a, b, where, stats):
    if a < 0 or b < 0 or b > a * a:
        raise Invalid(f"{where}: block a={a} b={b} violates 0 <= b <= a^2")
    if a == 0:
        stats["zero-blocks"] += 1
        return ZERO, "zero"
    d = a * a - b
    mid = b * b - d * d / 2
    itp = b ** 3 / (a * a)
    best = max(ZERO, mid, itp)
    rule = ("zero" if best == 0 else "collision" if mid > itp
            else "interp" if itp > mid else "tie")
    return best, rule


def sector_traces(vals):
    return [sum((vals[z] if not parity(e & z) else -vals[z] for z in range(8)), ZERO) / 8
            for e in range(8)]


def same_axis(p, interp=True):
    if p <= 0:
        return ZERO, "zero"
    col = 1 - (1 / p - 1) ** 2 / 2
    best = max(ZERO, col, p) if interp else max(ZERO, col)
    rule = "zero" if best == 0 else "interp" if (interp and p > col) else "collision"
    return best, rule


def exp_bracket(x, terms=40):
    """Exact lo < exp(-x) < hi for 0 < x < 1 from consecutive alternating partial sums."""
    s, t, prev = ONE, ONE, ONE
    for k in range(1, terms + 1):
        prev = s
        t = -t * x / k
        s += t
    return min(prev, s), max(prev, s)


def classify(v, lo, hi):
    if v >= hi:
        return "certified"
    if v <= lo:
        return "not-certified"
    return "undecided"


def transition(table, rep, case, x, i, stats):
    """Policy endpoints for P_i(x with side i = 2), from x (x[i] == 1)."""
    x2 = dbl(x, i)
    at = [Fraction(partition(table, rep, case, x, electric_mask(i, z))) for z in range(8)]
    bt = [Fraction(partition(table, rep, case, x2, electric_mask(i, z))) for z in range(8)]
    where = f"{case} x={label(x)} i={i}"
    A, B = at[0], bt[0]
    B2 = B * B
    value, scalar_rule = block(A, B, where, stats)
    scalar = value / B2
    collision = max(ZERO, 1 - (A * A - B) ** 2 / (2 * B2))
    ae, be = sector_traces(at), sector_traces(bt)
    total, sector_rules = ZERO, []
    for e in range(8):
        value, rule = block(ae[e], be[e], f"{where} e={e}", stats)
        total += value
        sector_rules.append(rule)
    sectors = total / B2
    one_by_z, split_ok = {}, True
    for z in range(1, 8):
        total = ZERO
        for sign, side in ((1, 0), (-1, 1)):
            a = (at[0] + sign * at[z]) / 2
            b = (bt[0] + sign * bt[z]) / 2
            members = [e for e in range(8) if parity(e & z) == side]
            split_ok &= (a == sum((ae[e] for e in members), ZERO)
                         and b == sum((be[e] for e in members), ZERO))
            total += block(a, b, f"{where} z={z}", stats)[0]
        one_by_z[z] = total / B2
    one = max(one_by_z.values())
    seam = max(one_by_z[z] for z in (1, 2, 4))
    P = B / (A * A)
    dimless = ZERO
    for a, b in zip(ae, be):
        if a:
            p, q = a / A, b / B
            dimless += max(ZERO, q * q - (p * p / P - q) ** 2 / 2, P * q ** 3 / (p * p))
    checks = {
        "split-equals-sector-sums": split_ok,
        "scalar-equals-same-axis-map": scalar == same_axis(P)[0],
        "sectors-equal-dimensionless-form": sectors == dimless,
        "order-sectors>=one>=scalar>=collision": sectors >= one >= scalar >= collision,
        "order-one>=seam": one >= seam,
        "range-0-1": all(0 <= v <= 1 for v in (collision, scalar, seam, one, sectors)),
    }
    best_z = [axes(i, z) for z in range(1, 8) if one_by_z[z] == one]
    note(f"DECISION base {where} P={show(P)} collision={show(collision)} "
         f"scalar={show(scalar)}/{scalar_rule} "
         f"interp={'active' if scalar > collision else 'inactive'} one={show(one)} "
         f"best-twist-axes={'|'.join(best_z)} seam={show(seam)} "
         f"seam-is-best={'yes' if seam == one else 'no'} sectors={show(sectors)} "
         f"sector-rules={','.join(sector_rules)}")
    return {"P": P, "collision": collision, "scalar": scalar, "one": one,
            "seam": seam, "sectors": sectors, "checks": checks}


# ------------------------------------------------------------ recurrence

def propagate(exact, base, interp=True):
    lb, how = {}, {}
    for n in NODES:
        if n in exact:
            lb[n], how[n] = exact[n], "exact"
        elif n in base:
            lb[n], how[n] = base[n], "base"
        else:
            lb[n], how[n] = ZERO, "trivial"
    excess, rounds, changed = set(), 0, True
    while changed:
        changed = False
        rounds += 1
        if rounds > 4 * len(NODES):
            return lb, how, rounds, excess, False
        for n in NODES:
            j, z = n
            cands = []
            if z[j] == 2:
                v, r = same_axis(lb[(j, hlv(z, j))], interp)
                cands.append((v, "same-axis/" + r))
            for i in range(4):
                if i != j and z[i] >= 2:
                    y = hlv(z, i)
                    den = exact.get((i, y))
                    v = lb[(i, dbl(y, j))] * lb[(j, y)] ** 2
                    if den is not None:
                        v /= den * den
                    cands.append((v, f"cross-axis/{i}/"
                                  + ("exact-denominator" if den is not None else "denominator-one")))
            for v, r in cands:
                if n in exact:
                    if v > exact[n]:
                        excess.add((n, r))
                    continue
                v = floor_grid(v)
                if v > lb[n]:
                    lb[n], how[n], changed = v, r, True
    return lb, how, rounds, excess, True


def final(lb):
    legs = [lb[n] for n in LEG_NODES]
    cube, path = ZERO, None
    for sigma in permutations(range(4)):
        x, val = (2, 2, 2, 2), ONE
        for k, d in enumerate(sigma):
            val *= lb[(d, x)] ** (2 ** (3 - k))
            x = dbl(x, d)
        if val > cube:
            cube, path = val, sigma
    return floor_grid(cube), legs, path


# ---------------------------------------------------------- unit controls

def unit_controls(lo, hi):
    stats = Counter()
    even, odd = [Fraction(44)], [Fraction(3), Fraction(3)]
    zt = [sum(even) + sum(odd), sum(even) - sum(odd)]
    z2t = [sum(u * u for u in even) + sum(u * u for u in odd),
           sum(u * u for u in even) - sum(u * u for u in odd)]
    A, B = zt[0], z2t[0]
    scalar = block(A, B, "unit", stats)[0] / (B * B)
    collision = 1 - Fraction(546, 1954) ** 2 / 2
    two = sum(block((zt[0] + s * zt[1]) / 2, (z2t[0] + s * z2t[1]) / 2, "unit", stats)[0]
              for s in (1, -1)) / (B * B)
    target = Fraction(44 ** 4 + 2 * 3 ** 4, 1954 ** 2)
    control("unit-44-3-3-unrefined", (A, B) == (50, 1954) and scalar == collision
            and collision < Fraction(961, 1000), show(scalar))
    control("unit-44-3-3-two-sector", two == target and target > Fraction(981, 1000), show(two))
    control("unit-44-3-3-threshold", classify(scalar, lo, hi) == "not-certified"
            and classify(two, lo, hi) == "certified")
    eig = {e: ([Fraction(e + 2, 11), Fraction(1, 7)] if e % 3 == 0 else [Fraction(e + 1, 9)])
           for e in range(8)}
    eig[5] = []
    a_true = [sum(eig[e], ZERO) for e in range(8)]
    b_true = [sum((u ** 2 for u in eig[e]), ZERO) for e in range(8)]
    c_true = sum((u ** 4 for e in range(8) for u in eig[e]), ZERO)
    zz = [sum(((-1) ** parity(e & z) * a_true[e] for e in range(8)), ZERO) for z in range(8)]
    bound = sum((block(a_true[e], b_true[e], "unit", stats)[0] for e in range(8)), ZERO)
    control("fourier-round-trip-and-two-eigenvalue-exactness",
            sector_traces(zz) == a_true and bound == c_true)


# ------------------------------------------------------------------ cases

def run_case(table, rep, case, lo, hi):
    stats = Counter()
    exact = {}
    for z in BASIC:
        for j in range(4):
            if z[j] == 1:
                a = partition(table, rep, case, z)
                p = Fraction(partition(table, rep, case, dbl(z, j)), a * a)
                if not 0 < p <= 1:
                    raise Invalid(f"exact purity {p} outside (0, 1] at z={label(z)} j={j}")
                exact[(j, z)] = p
    trans, base_lines = {}, []
    for x in BASIC:
        for i in range(4):
            if x[i] == 1:
                t = transition(table, rep, case, x, i, stats)
                trans[(x, i)] = t
                base_lines.append(f"base {case} {' '.join(map(str, x))} {i} "
                                  f"{show(t['scalar'])} {show(t['one'])} {show(t['sectors'])}")
    for name in trans[(BASIC[0], 0)]["checks"]:
        bad = [k for k, t in trans.items() if not t["checks"][name]]
        control(f"{case} base {name}", not bad,
                f"{len(bad)} failures" + (f"; first {bad[0]}" if bad else ""))
    for key, count in sorted(stats.items()):
        note(f"SPECIAL {case} {key} {count}")
    note(f"GAIN base {case} "
         + " ".join(f"{p}>{q}={sum(t[p] > t[q] for t in trans.values())}/32"
                    for p, q in (("sectors", "scalar"), ("sectors", "one"), ("one", "scalar"))))
    note(f"INTERP base {case} scalar>collision at "
         f"{sum(t['scalar'] > t['collision'] for t in trans.values())}/32")
    note(f"SEAM base {case} coordinate seam equals best involution at "
         f"{sum(t['seam'] == t['one'] for t in trans.values())}/32")

    finals, final_lines = {}, []
    for pol in POLICIES + ("seam", "collision-baseline"):
        source = "collision" if pol == "collision-baseline" else pol
        base = {(i, dbl(x, i)): floor_grid(t[source]) for (x, i), t in trans.items()}
        lb, how, rounds, excess, ok = propagate(exact, base, interp=pol != "collision-baseline")
        control(f"{case} {pol} recurrence-fixed-point", ok, f"{rounds} rounds")
        control(f"{case} {pol} endpoints-below-exact-and-one",
                not excess and max(lb.values()) <= 1, f"{len(excess)} exceedances")
        cube, legs, path = final(lb)
        finals[pol] = (cube, legs)
        line = f"final {case} {pol} {show(cube)} " + " ".join(map(show, legs))
        if pol in POLICIES:
            final_lines.append(line)
        else:
            note("SIDE", line)
        refined = sum(1 for n in base if how[n] != "base")
        zeros = sum(1 for n in NODES if lb[n] == 0)
        note(f"DECISION final {case} {pol} cube-path={'>'.join(map(str, path or ()))} "
             + " ".join(f"leg{i}={how[n]}" for i, n in enumerate(LEG_NODES))
             + f" interp-steps={sum(1 for r in how.values() if r == 'same-axis/interp')}"
             f" base-refined={refined} zero-endpoints={zeros}")
        note(f"THRESHOLD {case} {pol} cube={classify(cube, lo, hi)} "
             + " ".join(f"leg{i}={classify(v, lo, hi)}" for i, v in enumerate(legs))
             + f" best-leg={classify(max(legs), lo, hi)}")
        for i, v in enumerate(legs):
            if cube > v:
                note(f"DOMINANCE {case} {pol} cube endpoint exceeds leg{i} endpoint")

    def ge(p, q):
        return finals[p][0] >= finals[q][0] and all(
            u >= v for u, v in zip(finals[p][1], finals[q][1]))

    control(f"{case} final sectors>=one>=scalar", ge("sectors", "one") and ge("one", "scalar"))
    control(f"{case} final one>=seam", ge("one", "seam"))
    control(f"{case} final scalar>=collision-baseline", ge("scalar", "collision-baseline"))
    control(f"{case} final range-0-1", all(0 <= v <= 1 for c, legs in finals.values()
                                           for v in (c, *legs)))
    note(f"INTERP final {case} scalar "
         f"{'exceeds' if not ge('collision-baseline', 'scalar') else 'equals'} collision-baseline")
    if ge("one", "seam") and ge("seam", "one"):
        note(f"SEAM final {case} one coordinate seam per transition equals best involution")
    names = ("cube", "leg0", "leg1", "leg2", "leg3")
    for p, q in (("sectors", "scalar"), ("sectors", "one"), ("one", "scalar")):
        strict = [nm for nm, u, v in zip(names, (finals[p][0], *finals[p][1]),
                                         (finals[q][0], *finals[q][1])) if u > v]
        note(f"GAIN final {case} {p}>{q} at {','.join(strict) or 'none'}")
    if case == "Z":
        unit = (all(t[k] == 1 for t in trans.values() for k in POLICIES)
                and all(c == 1 and all(v == 1 for v in legs)
                        for c, legs in (finals[p] for p in POLICIES)))
        control("Z equality-and-unity", unit)
    return base_lines, final_lines, trans, finals


def predictions(done, lo, hi):
    def say(name, verdict, detail=""):
        note("PREDICTION", name, verdict, detail)

    for case in ("A", "B"):
        if case not in done:
            say(f"{case}-strict-sector-base-gain", "UNDECIDED", "case invalid")
            continue
        trans = done[case][0].values()
        n_sc = sum(t["sectors"] > t["scalar"] for t in trans)
        n_on = sum(t["sectors"] > t["one"] for t in trans)
        say(f"{case}-strict-sector-base-gain", "HOLDS" if n_sc else "FAILS",
            f"sectors>scalar {n_sc}/32, sectors>one {n_on}/32")
    if "A" not in done:
        say("A-strict-target-gain", "UNDECIDED", "case invalid")
        say("A-last-leg-1/45", "UNDECIDED", "case invalid")
        return
    finals = done["A"][1]
    sec = (finals["sectors"][0], *finals["sectors"][1])
    sca = (finals["scalar"][0], *finals["scalar"][1])
    one = (finals["one"][0], *finals["one"][1])
    say("A-strict-target-gain", "HOLDS" if any(u > v for u, v in zip(sec, sca)) else "FAILS",
        f"vs one: {'strict' if any(u > v for u, v in zip(sec, one)) else 'none'}")
    verdict = classify(max(finals["sectors"][1]), lo, hi)
    say("A-last-leg-1/45", {"certified": "HOLDS", "not-certified": "FAILS"}.get(verdict, "UNDECIDED"),
        f"best sectors leg {show(max(finals['sectors'][1]))}")


def main(argv):
    if len(argv) != 2:
        note("usage: python3 comparator.py TABLE")
        return 2
    lo, hi = exp_bracket(COST)
    control("exp-bracket", 0 < lo < hi < 1 and hi - lo < Fraction(1, 10 ** 40),
            f"exp(-1/45) in [{show(lo)}, {show(hi)}+]")
    unit_controls(lo, hi)
    table = read_table(argv[1])
    rep = validate(table)
    symmetry_control(table, rep)
    electric_control(rep)
    base_out, final_out, done = [], [], {}
    for case in CASES:
        try:
            b, f, trans, finals = run_case(table, rep, case, lo, hi)
        except Invalid as exc:
            control(f"{case} derivation-assumptions", False, str(exc))
            continue
        control(f"{case} derivation-assumptions", True, "every block has 0 <= B_e <= A_e^2")
        base_out += b
        final_out += f
        done[case] = (trans, finals)
    predictions(done, lo, hi)
    for line in base_out + final_out:
        print(line)
    failed = [n for n, ok in CONTROLS if not ok]
    note(f"SUMMARY controls {len(CONTROLS) - len(failed)} pass, {len(failed)} fail")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
