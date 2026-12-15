#!/usr/bin/env python3
"""YM-R437 independent exact CPU reader (blinded author).

Sources read while writing this file: ledger/evidence/YM-R437/design.md and schema.md, and
the frozen R435 independent reader ../YM-R435/integer_opus.py, read for its geometry
conventions only. The pinned checkout contained no R437 source or output, so none was consulted.

R435 REUSE (declared): at run time this file imports ../YM-R435/integer_opus.py by path.
It is used only as an external cross-check:
  (1) its cube Geometry must match the geometry derived here (link index 3v+a,
      vertex x+2y+4z, seams, stars, winding loops, plaquette boundaries, marked xy
      plaquette at vertex 0);
  (2) its exact integer Stage I values Z2, Z2_P0 and MARKED must match the values
      recomputed here for all 16 cube coupling/sector pairs.
No emitted number is taken from R435.

Standard output: exactly the 34 registered rows of schema.md. Diagnostics go to stderr.
  block COUPLING P COMPLEMENT A D C H      (8 per coupling, P = 0, 2, ..., 14)
  trace COUPLING S Z2 P0 PPLUS FIT         (8 per coupling, S = 0..7)
  retention COUPLING PPLUS FIT             (1 per coupling)
With --control lost-offdiag|wrong-bit, the script runs a registered failure control
instead. It prints nothing on stdout and exits 0 only if the checks reject the control.

Choices made independently of the original reader.
  Neutral chart: this does not use plaquette boundaries. It takes the fundamental cycles of a
    BFS spanning tree rooted at the last vertex (links scanned in descending order).
    Their flux is cancelled against three carrier cycles. The result is projected along w
    onto the complement C, whose pivot bit is zero, and echelonized with LOW-bit pivots.
    Coordinate bits 0..12 hold the C basis and bit 13 holds w, so the partner of rep i is
    i + 8192. The script checks that the span equals the plaquette span and that the chart
    inverts.
  Magnetic kernel: computed on the Fourier side, m^(k) = prod_P (3 + chi_k(dP))
    = 2^(24 + #{P : chi_k(dP) = +1}), followed by one exact inverse Walsh transform.
  Repeated trace: the squared compressed entry
        [m0 (a_x a_y + b_x b_y) + m1 (a_x b_y + b_x a_y)]^2 / (n_x n_y)
    is expanded in monomials of a', b' (channels A = a'^2/n, B = b'^2/n, G = a'b'/n):
        B00(A,A) + B00(B,B) + 2 B00(G,G) + 2 B11(A,B) + 2 B11(G,G)
                 + 4 B01(A,G) + 4 B01(B,G),
    where the kernels on C are m0^2, m1^2 and m0 m1. An independent full-space control
    uses P = D1 + D2 S_w and A = D^1/2 M D^1/2:
        Tr[(PAP)^2] = B_{m^2}(D1 d, D1 d) + 2 B_h(D1 d, D2 r) + B_{m^2(.+w)}(D2 r, D2 r),
    with r_x = sqrt(d_x d_{x+w}), computed by exact FWHT on all 16384 states.
    The two results must agree exactly.
No expected tilt, sign or ordering is hardcoded. Every column is computed from transfer data.
"""

import argparse
import importlib.util
import os
import sys
from fractions import Fraction
from math import gcd
from operator import mul

LENGTHS = (2, 2, 2)
X, Y, Z = 0, 1, 2
PLANES = ((X, Y), (X, Z), (Y, Z))
COUPLINGS = ("free", "interacting")
SECTORS = tuple(range(8))
REPS = tuple(range(0, 16, 2))          # compact patterns with pivot (bit zero) clear
TILT_SCALE = 16
GAIN_FLOOR = Fraction(1, 6912)
NEUTRAL_DIM = 14
COMPLEMENT_DIM = 13
COMPLETIONS = 1 << (20 - 7 - 3)
EXPECTED_ROWS = 34


class CheckFailure(Exception):
    pass


def require(ok, message):
    if not ok:
        raise CheckFailure(message)


def note(message):
    print(message, file=sys.stderr, flush=True)


def weight(mask):
    return bin(mask).count("1")


def dot(a, b):
    return sum(map(mul, a, b))


def lcm(a, b):
    return a // gcd(a, b) * b


# ----------------------------------------------------------------------------- Walsh
def wht(values):
    """Unnormalized Walsh-Hadamard transform, stages applied from the top bit down."""
    a = list(values)
    n = len(a)
    require(n > 0 and n & (n - 1) == 0, "Walsh length is not a power of two")
    half = n >> 1
    while half:
        width = half << 1
        for base in range(0, n, width):
            lo = a[base:base + half]
            hi = a[base + half:base + width]
            a[base:base + width] = ([p + q for p, q in zip(lo, hi)]
                                    + [p - q for p, q in zip(lo, hi)])
        half >>= 1
    return a


def unwht(values):
    n = len(values)
    out = wht(values)
    require(all(v % n == 0 for v in out), "inverse Walsh transform is not exact")
    return [v // n for v in out]


def self_test_transforms():
    n = 16
    f = [(7 * i * i + 3 * i + 1) % 11 - 5 for i in range(n)]
    g = [(5 * i + 2) % 7 - 3 for i in range(n)]
    k = [(i * i + 4) % 9 for i in range(n)]
    naive = [sum(f[c] * (-1) ** weight(q & c) for c in range(n)) for q in range(n)]
    require(wht(f) == naive, "Walsh transform disagrees with the naive character sum")
    require(unwht(wht(f)) == f, "Walsh transform does not invert")
    pair = sum(f[x] * k[x ^ y] * g[y] for x in range(n) for y in range(n))
    total = sum(p * q * r for p, q, r in zip(wht(f), wht(k), wht(g)))
    require(total % n == 0 and total // n == pair, "Parseval pairing control fails")


# ----------------------------------------------------------------------------- GF(2)
class LowPivotBasis:
    """GF(2) echelon with lowest-set-bit pivots; combinations index inserted vectors."""

    def __init__(self):
        self.rows = []
        self.count = 0

    def reduce(self, vector):
        combo = 0
        for pivot, row, row_combo in self.rows:
            if vector >> pivot & 1:
                vector ^= row
                combo ^= row_combo
        return vector, combo

    def insert(self, vector):
        residual, combo = self.reduce(vector)
        if residual == 0:
            return False
        self.rows.append(((residual & -residual).bit_length() - 1, residual,
                          combo ^ (1 << self.count)))
        self.count += 1
        return True


def gf2_rank(vectors):
    basis = LowPivotBasis()
    return sum(1 for v in vectors if basis.insert(v))


# ----------------------------------------------------------------------------- lattice
class Lattice:
    def __init__(self, lengths=LENGTHS):
        self.lengths = lengths
        self.nv = lengths[0] * lengths[1] * lengths[2]
        self.ne = 3 * self.nv
        self.ends = [(v, self.step(v, a)) for v in range(self.nv) for a in range(3)]
        self.stars = [0] * self.nv
        for link, (p, q) in enumerate(self.ends):
            require(p != q, "unexpected self-loop on the periodic cube")
            self.stars[p] ^= 1 << link
            self.stars[q] ^= 1 << link
        self.seam = [0, 0, 0]
        for link in range(self.ne):
            v, a = divmod(link, 3)
            if self.coords(v)[a] == lengths[a] - 1:
                self.seam[a] |= 1 << link
        self.plaquettes = [self.plaquette_mask(v, plane)
                           for v in range(self.nv) for plane in PLANES]
        self.loops = [self.loop(a) for a in range(3)]

    def coords(self, v):
        lx, ly, _ = self.lengths
        return (v % lx, (v // lx) % ly, v // (lx * ly))

    def vertex(self, c):
        lx, ly, _ = self.lengths
        return c[0] + lx * (c[1] + ly * c[2])

    def step(self, v, a):
        c = list(self.coords(v))
        c[a] = (c[a] + 1) % self.lengths[a]
        return self.vertex(c)

    def plaquette_mask(self, v, plane):
        a, b = plane
        mask = 0
        for link in (3 * v + a, 3 * self.step(v, a) + b, 3 * self.step(v, b) + a, 3 * v + b):
            mask ^= 1 << link
        return mask

    def loop(self, a):
        mask, v = 0, 0
        for _ in range(self.lengths[a]):
            mask ^= 1 << (3 * v + a)
            v = self.step(v, a)
        require(v == 0, "winding loop does not close")
        return mask

    def closed(self, mask):
        return all(weight(mask & star) % 2 == 0 for star in self.stars)

    def flux(self, mask):
        return sum((weight(mask & self.seam[a]) & 1) << a for a in range(3))

    def validate(self):
        incidence = [0] * self.ne
        for mask in self.plaquettes:
            require(weight(mask) == 4 and self.closed(mask) and self.flux(mask) == 0,
                    "plaquette boundary is not a neutral closed four-cycle")
            for link in range(self.ne):
                incidence[link] += mask >> link & 1
        require(all(c == 4 for c in incidence), "link not in exactly four plaquettes")
        require(gf2_rank(self.stars) == self.nv - 1, "Gauss constraints have wrong rank")
        for a, loop in enumerate(self.loops):
            require(self.closed(loop) and self.flux(loop) == 1 << a, f"winding loop {a} wrong")
        return self


def tree_cycles(lat):
    root = lat.nv - 1
    path = {root: 0}
    queue, tree, head = [root], set(), 0
    while head < len(queue):
        v = queue[head]
        head += 1
        for link in range(lat.ne - 1, -1, -1):
            p, q = lat.ends[link]
            if v == p:
                u = q
            elif v == q:
                u = p
            else:
                continue
            if u not in path:
                path[u] = path[v] ^ (1 << link)
                tree.add(link)
                queue.append(u)
    require(len(queue) == lat.nv and len(tree) == lat.nv - 1, "spanning tree is incomplete")
    cycles = []
    for link in range(lat.ne):
        if link not in tree:
            p, q = lat.ends[link]
            cycle = (1 << link) ^ path[p] ^ path[q]
            require(cycle and lat.closed(cycle), "fundamental cycle is not closed")
            cycles.append(cycle)
    return cycles


def cancel_flux(lat, cycles):
    carriers, neutral = [], []
    for cycle in cycles:
        flux, mask = lat.flux(cycle), cycle
        for pivot, carrier_flux, carrier_mask in carriers:
            if flux >> pivot & 1:
                flux ^= carrier_flux
                mask ^= carrier_mask
        if flux:
            carriers.append((flux.bit_length() - 1, flux, mask))
        else:
            neutral.append(mask)
    require(len(carriers) == 3, "cycle fluxes do not span the three center bits")
    return neutral


class Chart:
    def __init__(self, lat, w, pivot):
        self.w, self.pivot = w, pivot
        cycles = tree_cycles(lat)
        require(len(cycles) == lat.ne - lat.nv + 1 and gf2_rank(cycles) == len(cycles),
                "cycle space has the wrong dimension")
        neutral = cancel_flux(lat, cycles)
        require(len(neutral) == NEUTRAL_DIM, f"neutral dimension {len(neutral)}")
        span = LowPivotBasis()
        for mask in neutral:
            require(lat.closed(mask) and lat.flux(mask) == 0, "neutral vector not neutral")
            require(span.insert(mask), "neutral vectors are dependent")
        require(gf2_rank(lat.plaquettes) == NEUTRAL_DIM, "plaquette span has the wrong rank")
        require(all(span.reduce(p)[0] == 0 for p in lat.plaquettes),
                "tree neutral span differs from the plaquette span")
        require(w in lat.plaquettes and w >> pivot & 1, "patch or pivot is wrong")
        picker, comp = LowPivotBasis(), []
        for mask in neutral:
            projected = mask ^ w if mask >> pivot & 1 else mask
            if picker.insert(projected):
                comp.append(projected)
        require(len(comp) == COMPLEMENT_DIM, f"complement dimension {len(comp)}")
        for mask in comp:
            require(lat.closed(mask) and lat.flux(mask) == 0 and not mask >> pivot & 1,
                    "complement vector is not neutral with pivot zero")
        require(picker.reduce(w)[0] != 0, "w lies in the pivot-zero complement")
        self.comp = comp
        self.basis = LowPivotBasis()
        for mask in comp:
            require(self.basis.insert(mask), "complement chart is dependent")
        self.wbit = 1 << COMPLEMENT_DIM

    def coordinate(self, mask):
        t = mask >> self.pivot & 1
        residual, combo = self.basis.reduce(mask ^ self.w if t else mask)
        require(residual == 0, "mask is not in the neutral subspace")
        return combo | (self.wbit if t else 0)


class Sector:
    def __init__(self, lat, chart, label, patch_links):
        w, pivot = chart.w, chart.pivot
        rep = 0
        for a in range(3):
            if label >> a & 1:
                rep ^= lat.loops[a]
        if rep >> pivot & 1:
            rep ^= w
        require(lat.closed(rep) and lat.flux(rep) == label and not rep >> pivot & 1,
                f"sector {label} representative is wrong")
        reps = [rep]
        for mask in chart.comp:
            reps = reps + [x ^ mask for x in reps]
        half = len(reps)
        states = reps + [x ^ w for x in reps]
        require(half == 1 << COMPLEMENT_DIM and len(set(states)) == 2 * half,
                f"sector {label} states repeat")
        for i, x in enumerate(states):
            require(chart.coordinate(x ^ rep) == i, f"sector {label}: chart does not invert")
        E = lat.ne
        self.d = [1 << (E - weight(x)) for x in states]
        self.r = []
        for x in states:
            twice = 2 * E - weight(x) - weight(x ^ w)
            require(twice % 2 == 0, "off-diagonal root is not a power of two")
            self.r.append(1 << (twice // 2))
        self.pats = [sum((x >> link & 1) << j for j, link in enumerate(patch_links))
                     for x in states]
        self.empty = [x & w == 0 for x in states]
        for i in range(half):
            p = self.pats[i]
            require(p & 1 == 0, f"sector {label}: representative carries the pivot")
            require(self.pats[i + half] == p ^ 15,
                    f"sector {label}: partner pattern is not the complement")
            require(self.empty[i] == (p == 0) and not self.empty[i + half],
                    f"sector {label}: empty patch does not match pattern zero")
            require(self.r[i + half] == self.r[i], "off-diagonal root is not symmetric")
        counts = [0] * 16
        for p in self.pats:
            counts[p] += 1
        require(all(c == COMPLETIONS for c in counts),
                f"sector {label}: completions per pattern {counts}")


# ----------------------------------------------------------------------------- transfer
def magnetic(lat, chart, coupling):
    size = 1 << NEUTRAL_DIM
    if coupling == "free":
        m = [0] * size
        m[0] = 4 ** lat.ne
        return m
    shifts = [chart.coordinate(p) for p in lat.plaquettes]
    m_hat = [1 << (len(shifts) + sum(1 for s in shifts if weight(k & s) % 2 == 0))
             for k in range(size)]
    m = unwht(m_hat)
    require(min(m) >= 0, "negative magnetic coefficient")
    require(sum(m) == 4 ** len(lat.plaquettes), "magnetic kernel lost a plaquette factor")
    return m


def tilt(a, d):
    s, delta = a + d, a - d
    if s == 0 or delta == 0:
        return 0
    q = (TILT_SCALE * abs(delta)) // s
    return q if delta > 0 else -q


def fit_coupling(lat, chart, sectors, coupling, control):
    m = magnetic(lat, chart, coupling)
    size = len(m)
    half = size >> 1
    m2 = [v * v for v in m]
    h = [m[i] * m[i ^ half] for i in range(size)]
    data = {"m2_hat": wht(m2), "h_hat": wht(h),
            "half_hats": (wht(m2[:half]), wht(m2[half:]), wht(h[:half]))}
    records = []
    for label, sec in zip(SECTORS, sectors):
        d_hat = wht(sec.d)
        m2d = unwht(list(map(mul, data["m2_hat"], d_hat)))
        hd = unwht(list(map(mul, data["h_hat"], d_hat)))
        d0 = [dx if e else 0 for dx, e in zip(sec.d, sec.empty)]
        m2d0 = unwht(list(map(mul, data["m2_hat"], wht(d0))))
        a, c = [0] * 16, [0] * 16
        for p, dx, rx, u1, u2 in zip(sec.pats, sec.d, sec.r, m2d, hd):
            a[p] += dx * u1
            c[p] += rx * u2
        rec = {"Z2": dot(sec.d, m2d), "P0": dot(d0, m2d0), "MARKED": dot(sec.r, hd),
               "a": a, "c": c, "m2d": m2d, "hd": hd}
        where = f"{coupling} sector {label}"
        require(rec["Z2"] > 0 and sum(a) == rec["Z2"], f"{where}: patch diagonal != Z2")
        require(sum(c) == rec["MARKED"], f"{where}: patch off-diagonal != marked trace")
        require(all(c[p] == c[p ^ 15] for p in range(16)), f"{where}: c_p != c_(p^w)")
        require(0 <= rec["P0"] <= rec["Z2"], f"{where}: P0 trace out of range")
        if coupling == "free":
            require(rec["MARKED"] == 0 and not any(c), f"{where}: free off-diagonal nonzero")
            for p in range(16):
                k = 2 * (4 - 2 * weight(p))
                require(a[p] << max(0, -k) == a[p ^ 15] << max(0, k),
                        f"{where}: free ratio a_p/a_(p^w) != 2^{k}")
        records.append(rec)
    A = [sum(r["a"][p] for r in records) for p in range(16)]
    C = [sum(r["c"][p] for r in records) for p in range(16)]
    if control == "lost-offdiag":
        C = [0] * 16
    z2 = sum(r["Z2"] for r in records)
    marked = sum(r["MARKED"] for r in records)
    require(sum(A) == z2, f"{coupling}: density trace != sum of sector Z2")
    require(sum(C) == marked and 2 * sum(C[P] for P in REPS) == marked,
            f"{coupling}: marked off-diagonals != R435 marked trace")
    require(all(C[p] == C[p ^ 15] for p in range(16)), f"{coupling}: global c not paired")
    if coupling == "interacting":
        require(marked > 0, "interacting marked trace vanishes; off-diagonal control vacuous")
    H, gain = {}, Fraction(0)
    for P in REPS:
        a, d, c = A[P], A[P ^ 15], C[P]
        s, delta = a + d, a - d
        require(s > 0 and c >= 0 and c * c <= a * d and 2 * c <= s,
                f"{coupling} P={P}: density block is not positive")
        H[P] = tilt(a, d)
        t = Fraction(H[P], TILT_SCALE)
        g = (delta * t - 2 * c * t * t) / (1 + t * t)
        require(g >= 0, f"{coupling} P={P}: negative block gain")
        if H[P] != 0 and delta != 0:
            require(g > 0, f"{coupling} P={P}: nonzero tilt without strict gain")
        gain += g
    require(6 * (A[0] - A[15]) >= z2, f"{coupling}: hand bound a_0 - a_w >= Z2/6 fails")
    data.update(records=records, A=A, C=C, H=H, z2=z2, gain=gain / z2)
    require(data["gain"] >= GAIN_FLOOR, f"{coupling}: retention gain {data['gain']} < 1/6912")
    return data


def projector_table(kind, H):
    table = {}
    for P in REPS:
        if kind == "plain":
            u, v = 1, 1
        elif kind == "fit":
            u, v = TILT_SCALE + H[P], TILT_SCALE - H[P]
        else:
            u, v = (1, 0) if P == 0 else (0, 0)
        table[P] = (u, v, u * u + v * v)
    return table


def repeated_trace(data, sec, rec, table):
    L = 1
    for _, _, n in table.values():
        if n:
            L = lcm(L, n)
    size = len(sec.d)
    half = size >> 1
    # (i) compressed monomial expansion on the 8192 representatives
    A2, B2, G = [0] * half, [0] * half, [0] * half
    for i in range(half):
        u, v, n = table[sec.pats[i]]
        if n:
            q = L // n
            A2[i] = q * u * u * sec.d[i]
            B2[i] = q * v * v * sec.d[i + half]
            G[i] = q * u * v * sec.r[i]
    Ah, Bh, Gh = wht(A2), wht(B2), wht(G)
    K00, K11, K01 = data["half_hats"]
    total = 0
    for k in range(half):
        a, b, g = Ah[k], Bh[k], Gh[k]
        total += (K00[k] * (a * a + b * b + 2 * g * g) + 2 * K11[k] * (a * b + g * g)
                  + 4 * K01[k] * g * (a + b))
    require(total % half == 0, "compressed pairing is not integral")
    expanded = Fraction(total // half, L * L)
    # (ii) full-space operator control, P = D1 + D2 S_w
    f1, f2 = [0] * size, [0] * size
    for j in range(size):
        u, v, n = table[sec.pats[j & (half - 1)]]
        if n:
            q = L // n
            f1[j] = q * (v * v if j & half else u * u) * sec.d[j]
            f2[j] = q * u * v * sec.r[j]
    F1, F2 = wht(f1), wht(f2)
    m2h, hh = data["m2_hat"], data["h_hat"]
    total = 0
    for k in range(size):
        x1, x2 = F1[k], F2[k]
        tail = m2h[k] * x2 * x2
        total += m2h[k] * x1 * x1 + 2 * hh[k] * x1 * x2 + (-tail if k & half else tail)
    require(total % size == 0, "full-space pairing is not integral")
    direct = Fraction(total // size, L * L)
    require(direct == expanded, "a,b expansion disagrees with the full-space control")
    kept = Fraction(dot(f1, rec["m2d"]) + dot(f2, rec["hd"]), L)
    kept_blocks = sum((Fraction(u * u * rec["a"][P] + v * v * rec["a"][P ^ 15]
                                + 2 * u * v * rec["c"][P], n)
                       for P, (u, v, n) in table.items() if n), Fraction(0))
    require(kept == kept_blocks, "single-step retention differs between full space and blocks")
    return expanded, kept


def coupling_rows(coupling, sectors, data):
    A, C, H = data["A"], data["C"], data["H"]
    rows = [f"block {coupling} {P} {P ^ 15} {A[P]} {A[P ^ 15]} {C[P]} {H[P]}" for P in REPS]
    tables = {kind: projector_table(kind, H) for kind in ("plain", "fit", "p0")}
    kept_total = {"plain": Fraction(0), "fit": Fraction(0)}
    for label, sec, rec in zip(SECTORS, sectors, data["records"]):
        z2, values = rec["Z2"], {}
        for kind, table in tables.items():
            hat, kept = repeated_trace(data, sec, rec, table)
            eps = 1 - kept / z2
            where = f"{coupling} sector {label} {kind}"
            require(0 <= hat <= kept <= z2, f"{where}: compressed trace out of order")
            require((1 - eps) ** 2 * z2 <= hat <= z2, f"{where}: (1-eps)^2 Z2 <= Z2hat fails")
            values[kind] = (hat, kept)
        require(values["p0"][0] == rec["P0"], f"{coupling} sector {label}: P0 case != R435 P0")
        for kind in kept_total:
            kept_total[kind] += values[kind][1]
        rows.append(f"trace {coupling} {label} {z2} {rec['P0']} "
                    f"{values['plain'][0]} {values['fit'][0]}")
    retention = {}
    for kind in ("plain", "fit"):
        retention[kind] = kept_total[kind] / data["z2"]
        blocks = sum((Fraction(u * u * A[P] + v * v * A[P ^ 15] + 2 * u * v * C[P], n)
                      for P, (u, v, n) in tables[kind].items()), Fraction(0)) / data["z2"]
        require(retention[kind] == blocks, f"{coupling} {kind}: retention differs from blocks")
    require(retention["fit"] - retention["plain"] == data["gain"],
            f"{coupling}: retention difference != summed block gains")
    rows.append(f"retention {coupling} {retention['plain']} {retention['fit']}")
    return rows


# ----------------------------------------------------------------------------- R435 cross-check
def load_r435():
    # Declared reuse: frozen R435 independent reader, imported from ../YM-R435/.
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.normpath(os.path.join(here, os.pardir, "YM-R435", "integer_opus.py"))
    require(os.path.isfile(path), f"frozen R435 reader missing at {path}")
    spec = importlib.util.spec_from_file_location("ym_r435_integer_opus", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def check_r435_geometry(mod, lat, w):
    try:
        spec = next(s for s in mod.GEOMETRIES if s["name"] == "cube")
        g = mod.Geometry(spec, "plaquette").validate()
    except mod.SelfCheckError as err:
        raise CheckFailure(f"R435 geometry self-check failed: {err}")
    require(tuple(g.lengths) == lat.lengths and g.n_links == lat.ne, "R435 cube size differs")
    require(list(g.endpoints) == lat.ends, "R435 link endpoints differ")
    require(list(g.stars) == lat.stars and list(g.seam) == lat.seam, "R435 stars/seams differ")
    require(list(g.loops) == lat.loops, "R435 winding loops differ")
    require(g.marked == w, "R435 marked plaquette differs from the patch")
    require(sorted(g.boundaries) == sorted(lat.plaquettes), "R435 plaquette boundaries differ")


def check_r435_stage1(mod, fits):
    try:
        results = mod.compute_stage1("plaquette")
    except mod.SelfCheckError as err:
        raise CheckFailure(f"R435 Stage I self-check failed: {err}")
    seen = set()
    for name, coupling, sector, r in results:
        if name != "cube":
            continue
        mine = fits[coupling]["records"][sector]
        for theirs, ours in (("Z2", "Z2"), ("Z2_P0", "P0"), ("MARKED", "MARKED")):
            require(r[theirs] == mine[ours],
                    f"cube {coupling} sector {sector}: {theirs} differs from R435")
        seen.add((coupling, sector))
    require(len(seen) == len(COUPLINGS) * len(SECTORS), "R435 cube rows incomplete")


# ----------------------------------------------------------------------------- driver
def run(control):
    self_test_transforms()
    lat = Lattice().validate()
    w = lat.plaquette_mask(0, (X, Y))
    patch = sorted(link for link in range(lat.ne) if w >> link & 1)
    require(len(patch) == 4, "patch is not a four-link plaquette")
    pivot = patch[0]
    if control == "wrong-bit":
        outside = next(l for l in range(patch[-1] + 1, lat.ne) if not w >> l & 1)
        patch = patch[:-1] + [outside]
    r435 = load_r435()
    check_r435_geometry(r435, lat, w)
    chart = Chart(lat, w, pivot)
    sectors = [Sector(lat, chart, s, patch) for s in SECTORS]
    fits = {c: fit_coupling(lat, chart, sectors, c, control) for c in COUPLINGS}
    check_r435_stage1(r435, fits)
    for c in COUPLINGS:   # trained tilt profile reported before any repeated trace
        note(f"# tilt profile {c}: " + " ".join(f"{P}:{fits[c]['H'][P]}" for P in REPS))
    rows = []
    for c in COUPLINGS:
        rows.extend(coupling_rows(c, sectors, fits[c]))
    require(len(rows) == EXPECTED_ROWS, f"{len(rows)} rows, expected {EXPECTED_ROWS}")
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description="YM-R437 independent exact CPU reader")
    parser.add_argument("--control", choices=("lost-offdiag", "wrong-bit"))
    args = parser.parse_args(argv)
    try:
        rows = run(args.control)
    except CheckFailure as err:
        if args.control:
            note(f"# control {args.control} rejected: {err}")
            return 0
        note(f"# check failed: {err}")
        return 2
    if args.control:
        note(f"# control {args.control} ACCEPTED: checks did not detect it")
        return 1
    sys.stdout.write("\n".join(rows) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
