#!/usr/bin/env python3
"""YM-R435 independent exact CPU reader (blinded author).

Built only from the frozen ledger/evidence/YM-R435/design.md and schema.md.
I read no other files: no GPU code, no results, and no R413/R432/R434 text.
It uses only the Python standard library and exact big integers.

Modes (standard output carries only registered rows):
  stage1   (default) modular Stage I rows, 352 rows:
           sector GEOMETRY COUPLING SECTOR PRIME DIMENSION Z1 Z2 Z2_P0 REJECT0 MARKED
  integer  one exact integer row per geometry/coupling/sector, with 'integer' in PRIME
  sample   Stage II fourth-power sample at the first prime by direct finite XOR convolution:
           sample cube interacting SECTOR PRIME DIFFERENCE Z4_CONTRIBUTION Z4_P0_CONTRIBUTION
Options:
  --basis plaquette|mixed   neutral coordinate basis (every scalar row must be identical)
  --compare FILE            stage1 only: compare another reader's rows byte for byte
                            (no stdout; verdict on stderr; exit 0 identical / 2 rejected)
  --mutant NAME             omit-plaquette | omit-sector | perturb-residue; prints one row
                            'mutant NAME rejected' (exit 0) or 'mutant NAME accepted' (exit 1)
  --sectors S [S ...]       sample only: restrict the Stage II sample sectors (default 0..7)

Derivation summary.
  Links (v,a) have index 3v+a (vertex-major, bit axes x,y,z). The plaquette ab at v has links
  (v,a), (v+e_a,b), (v+e_b,a), (v,b). Physical (Gauss-law) masks are even-degree masks.
  Center bit b_a is the parity of the mask on the seam links (v,a) with coord_a(v) = L_a - 1.
  The neutral subspace is the span of the plaquette boundaries. Sector s is the coset
  loop_s + neutral, where loop_a is the fundamental winding loop along a through vertex 0.
  The spatial factor per plaquette is (1+1/2)/2 + (1-1/2)/2 U_P = (3+U_P)/4.
  The electric factor per link has ratio (1-1/3)/(1+1/3) = 1/2.
  This gives the integer scale 2^E * 4^E = 2^(3E).
"""

import argparse
import resource
import sys
import time
from fractions import Fraction
from operator import mul

PRIMES = (998244353, 1004535809, 469762049, 167772161, 754974721, 1224736769,
          2013265921, 1811939329, 2113929217, 1000000007, 1000000009)
MODULUS_PRODUCT = 1
for _p in PRIMES:
    MODULUS_PRODUCT *= _p

X, Y, Z = 0, 1, 2
PLANES = ((X, Y), (X, Z), (Y, Z))
COUPLINGS = ("free", "interacting")
SECTORS = tuple(range(8))
RECORD_FIELDS = ("Z1", "Z2", "Z2_P0", "REJECT0", "MARKED")
EXPECTED_STAGE1_ROWS = 352

GEOMETRIES = (
    {"name": "two-site", "lengths": (1, 1, 2), "links": 6, "plaquettes": 6,
     "cycle_dim": 5, "neutral_dim": 2, "sector_dim": 4, "marked_plane": (X, Z)},
    {"name": "cube", "lengths": (2, 2, 2), "links": 24, "plaquettes": 24,
     "cycle_dim": 17, "neutral_dim": 14, "sector_dim": 16384, "marked_plane": (X, Y)},
)


class SelfCheckError(Exception):
    pass


def require(condition, message):
    if not condition:
        raise SelfCheckError(message)


def popcount(value):
    return bin(value).count("1")


def dot(a, b):
    return sum(map(mul, a, b))


def log(message):
    print(message, file=sys.stderr, flush=True)


# ----------------------------------------------------------------------------- primes
def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    f = 3
    while f * f <= n:
        if n % f == 0:
            return False
        f += 2
    return True


def check_primes():
    require(len(set(PRIMES)) == len(PRIMES), "registered primes are not distinct")
    for p in PRIMES:
        require(p % 2 == 1 and is_prime(p), f"registered modulus {p} is not an odd prime")
    require(MODULUS_PRODUCT > 1 << 305, "modulus product does not exceed 2^305")


# ----------------------------------------------------------------------------- GF(2)
class Echelon:
    """GF(2) echelon rows, each remembered as a combination of the inserted vectors."""

    def __init__(self):
        self.rows = []          # (pivot bit, row vector, combination bitmask)
        self.size = 0

    def reduce(self, vector):
        combination = 0
        for pivot, row, row_combination in self.rows:
            if vector >> pivot & 1:
                vector ^= row
                combination ^= row_combination
        return vector, combination

    def add(self, vector):
        residual, combination = self.reduce(vector)
        if residual == 0:
            return False
        self.rows.append((residual.bit_length() - 1, residual,
                          combination ^ (1 << self.size)))
        self.size += 1
        return True


def gf2_rank(vectors):
    echelon = Echelon()
    return sum(1 for vector in vectors if echelon.add(vector))


# ----------------------------------------------------------------------------- geometry
class Geometry:
    def __init__(self, spec, basis_kind="plaquette", omit_periodic_plaquette=False):
        self.spec = spec
        self.name = spec["name"]
        self.lengths = spec["lengths"]
        self.basis_kind = basis_kind
        lx, ly, lz = self.lengths
        self.n_vertices = lx * ly * lz
        self.n_links = 3 * self.n_vertices
        self.endpoints = [(v, self.shift(v, a))
                          for v in range(self.n_vertices) for a in range(3)]

        self.seam = [0, 0, 0]
        for link in range(self.n_links):
            if self.is_seam_link(link):
                self.seam[link % 3] |= 1 << link

        # Vertex stars mod 2: a self-loop meets its vertex twice and drops out.
        self.stars = [0] * self.n_vertices
        for link, (p, q) in enumerate(self.endpoints):
            if p != q:
                self.stars[p] ^= 1 << link
                self.stars[q] ^= 1 << link

        self.plaquettes = []
        for v in range(self.n_vertices):
            for plane in PLANES:
                self.plaquettes.append((v, plane, self.plaquette_links(v, plane)))
        if omit_periodic_plaquette:
            periodic = [i for i, (_, _, links) in enumerate(self.plaquettes)
                        if any(self.is_seam_link(link) for link in links)]
            del self.plaquettes[periodic[-1]]

        self.loops = [self.winding_loop(a) for a in range(3)]
        self.marked = self.plaquette_mask(0, spec["marked_plane"])

    # coordinates ------------------------------------------------------------
    def coordinates(self, v):
        lx, ly, _ = self.lengths
        return (v % lx, (v // lx) % ly, v // (lx * ly))

    def vertex(self, c):
        lx, ly, _ = self.lengths
        return c[0] + lx * (c[1] + ly * c[2])

    def shift(self, v, a):
        c = list(self.coordinates(v))
        c[a] = (c[a] + 1) % self.lengths[a]
        return self.vertex(c)

    @staticmethod
    def link(v, a):
        return 3 * v + a

    def is_seam_link(self, link):
        v, a = divmod(link, 3)
        return self.coordinates(v)[a] == self.lengths[a] - 1

    # loops ------------------------------------------------------------------
    def plaquette_links(self, v, plane):
        a, b = plane
        return (self.link(v, a), self.link(self.shift(v, a), b),
                self.link(self.shift(v, b), a), self.link(v, b))

    @staticmethod
    def boundary(links):
        mask = 0
        for link in links:
            mask ^= 1 << link
        return mask

    def plaquette_mask(self, v, plane):
        return self.boundary(self.plaquette_links(v, plane))

    def winding_loop(self, a):
        mask, v = 0, 0
        for _ in range(self.lengths[a]):
            mask ^= 1 << self.link(v, a)
            v = self.shift(v, a)
        return mask

    def is_closed(self, mask):
        return all(popcount(mask & star) % 2 == 0 for star in self.stars)

    def center(self, mask):
        return sum((popcount(mask & self.seam[a]) & 1) << a for a in range(3))

    # validation and flux coordinates ----------------------------------------
    def validate(self):
        spec, name = self.spec, self.name
        require(self.n_links == spec["links"], f"{name}: {self.n_links} links registered {spec['links']}")
        require(len(self.plaquettes) == spec["plaquettes"],
                f"{name}: {len(self.plaquettes)} indexed plaquettes, registered {spec['plaquettes']}")
        indices = {(v, plane) for v, plane, _ in self.plaquettes}
        require(indices == {(v, plane) for v in range(self.n_vertices) for plane in PLANES},
                f"{name}: plaquette index set is incomplete")
        incidence = [0] * self.n_links
        for _, _, links in self.plaquettes:
            for link in links:
                incidence[link] += 1
        require(all(count == 4 for count in incidence),
                f"{name}: some link does not occur in exactly four plaquette slots")

        boundaries = [self.boundary(links) for _, _, links in self.plaquettes]
        for mask in boundaries:
            require(self.is_closed(mask) and self.center(mask) == 0,
                    f"{name}: plaquette boundary is not a neutral closed mask")

        cycle_dim = self.n_links - gf2_rank(self.stars)
        require(cycle_dim == spec["cycle_dim"], f"{name}: physical dimension {cycle_dim}")

        echelon = Echelon()
        basis = [mask for mask in boundaries if echelon.add(mask)]
        require(len(basis) == spec["neutral_dim"] and len(basis) + 3 == cycle_dim,
                f"{name}: neutral dimension {len(basis)}")
        if self.basis_kind == "mixed":
            basis = [basis[0]] + [basis[i] ^ basis[i - 1] for i in range(1, len(basis))]
        self.basis = basis
        self.echelon = Echelon()
        for mask in basis:
            require(self.echelon.add(mask), f"{name}: neutral basis is dependent")

        for a, loop in enumerate(self.loops):
            require(self.is_closed(loop) and self.center(loop) == 1 << a
                    and popcount(loop) == self.lengths[a],
                    f"{name}: winding loop along axis {a} is wrong")
        require(gf2_rank(boundaries + self.loops) == cycle_dim,
                f"{name}: loops and plaquettes do not span the physical space")
        require(self.marked != 0 and self.marked in boundaries,
                f"{name}: marked plaquette boundary is zero or missing")
        require((1 << len(basis)) == spec["sector_dim"], f"{name}: sector dimension")
        self.boundaries = boundaries
        return self

    def coordinate(self, mask):
        residual, combination = self.echelon.reduce(mask)
        require(residual == 0, f"{self.name}: mask {mask} is not neutral")
        return combination

    def sector_loop(self, sector):
        mask = 0
        for a in range(3):
            if sector >> a & 1:
                mask ^= self.loops[a]
        return mask

    def sector_states(self, sector):
        n = 1 << len(self.basis)
        states = [0] * n
        states[0] = self.sector_loop(sector)
        for c in range(1, n):
            low = c & -c
            states[c] = states[c ^ low] ^ self.basis[low.bit_length() - 1]
        require(self.is_closed(states[0]) and self.center(states[0]) == sector,
                f"{self.name}: sector {sector} representative is wrong")
        require(len(set(states)) == n, f"{self.name}: sector {sector} states repeat")
        return states


def gauge_average(geom, weight_empty, weight_occupied):
    """Sum over physical masks of prod_l weight(x_l), via the Gauss-law average over Z2^V."""
    total = 0
    for g in range(1 << geom.n_vertices):
        product = 1
        for p, q in geom.endpoints:
            sign = -1 if ((g >> p) ^ (g >> q)) & 1 else 1
            product *= weight_empty + sign * weight_occupied
        total += product
    require(total % (1 << geom.n_vertices) == 0, "gauge average is not integral")
    return total >> geom.n_vertices


# ----------------------------------------------------------------------------- algebra
def fwht(values):
    a = list(values)
    n, h = len(a), 1
    while h < n:
        for start in range(0, n, 2 * h):
            lo, hi = a[start:start + h], a[start + h:start + 2 * h]
            a[start:start + h] = [x + y for x, y in zip(lo, hi)]
            a[start + h:start + 2 * h] = [x - y for x, y in zip(lo, hi)]
        h *= 2
    return a


def convolve_with_transform(kernel_hat, values):
    """(k * f)(x) = sum_u k(u) f(x ^ u), exactly, from the transform of k."""
    n = len(values)
    product = [a * b for a, b in zip(kernel_hat, fwht(values))]
    out = fwht(product)
    require(all(v % n == 0 for v in out), "inexact inverse Walsh-Hadamard transform")
    return [v // n for v in out]


def magnetic_coefficients(geom, coupling):
    """m_u = [u] prod_P (3 + X_dP) in neutral coordinates (or 4^E delta for the free control)."""
    n = 1 << len(geom.basis)
    m = [0] * n
    if coupling == "free":
        m[0] = 4 ** geom.n_links
        return m
    m[0] = 1
    for mask in geom.boundaries:
        shift = geom.coordinate(mask)
        m = [3 * m[c] + m[c ^ shift] for c in range(n)]
    require(sum(m) == 4 ** geom.spec["plaquettes"], f"{geom.name}: plaquette product lost a factor")
    require(min(m) >= 0, f"{geom.name}: negative magnetic coefficient")
    return m


def electric_weights(geom, states):
    d = [1 << (geom.n_links - popcount(x)) for x in states]
    d0 = [dx if x & geom.marked == 0 else 0 for x, dx in zip(states, d)]
    return d, d0


# ----------------------------------------------------------------------------- stage I
def stage1_sector(geom, m, m2_hat, h_hat, w_coord, sector):
    states = geom.sector_states(sector)
    n, E, w = len(states), geom.n_links, geom.marked
    d, d0 = electric_weights(geom, states)
    m2_d = convolve_with_transform(m2_hat, d)
    m2_d0 = convolve_with_transform(m2_hat, d0)
    h_d = convolve_with_transform(h_hat, d)
    marked = 0
    for c, x in enumerate(states):
        partner = states[c ^ w_coord]
        require(partner == x ^ w, f"{geom.name}: marked shift left the coordinate chart")
        twice_exponent = 2 * E - popcount(x) - popcount(partner)
        require(twice_exponent % 2 == 0, f"{geom.name}: marked root is not a power of two")
        marked += h_d[c] << (twice_exponent // 2)
    retained = sum(1 for v in d0 if v)
    return {
        "dimension": n,
        "Z1": m[0] * sum(d),
        "Z2": dot(d, m2_d),
        "Z2_P0": dot(d0, m2_d0),
        "REJECT0": sum((a - b) * c for a, b, c in zip(d, d0, m2_d)),
        "MARKED": marked,
        "retained": retained,
        "rejected": n - retained,
        "sum_d": sum(d),
        "sum_d2": dot(d, d),
        "sum_d0_2": dot(d0, d0),
        "sum_rejected_d2": sum((a - b) * a for a, b in zip(d, d0)),
    }


def check_completeness(geom, coupling, m, records):
    where = f"{geom.name} {coupling}"
    physical = gauge_average(geom, 1, 1)
    require(physical == 1 << geom.spec["cycle_dim"], f"{where}: physical count {physical}")
    require(sum(r["dimension"] for r in records.values()) == physical,
            f"{where}: sectors do not exhaust the {physical} physical states")
    require(sum(r["Z1"] for r in records.values()) == m[0] * gauge_average(geom, 2, 1),
            f"{where}: sector Z1 values do not sum to the full trace")
    require(sorted(records) == list(SECTORS), f"{where}: sector labels {sorted(records)}")


def check_record(geom, coupling, sector, r):
    where = f"{geom.name} {coupling} sector {sector}"
    E, scale = geom.n_links, 3 * geom.n_links
    Z1, Z2, Z2P0, R, marked = (r[k] for k in RECORD_FIELDS)
    require(r["dimension"] == geom.spec["sector_dim"], f"{where}: dimension {r['dimension']}")
    require(0 < Z1 <= r["dimension"] << scale, f"{where}: Z1 out of bounds")
    for key in ("Z2", "Z2_P0", "REJECT0"):
        require(0 <= r[key] <= r["dimension"] << (2 * scale), f"{where}: {key} out of bounds")
    require(0 <= marked <= Z2, f"{where}: marked trace outside [0, Z2]")
    require(all(r[k] < MODULUS_PRODUCT for k in RECORD_FIELDS), f"{where}: beyond CRT range")

    if coupling == "free":       # factorizes as the electric histogram
        require(Z1 == 4 ** E * r["sum_d"], f"{where}: free Z1 does not factorize")
        require(Z2 == 16 ** E * r["sum_d2"], f"{where}: free Z2 does not factorize")
        require(Z2P0 == 16 ** E * r["sum_d0_2"], f"{where}: free Z2_P0 does not factorize")
        require(R == 16 ** E * r["sum_rejected_d2"], f"{where}: free REJECT0 does not factorize")
        require(marked == 0, f"{where}: free marked trace is nonzero")
    else:
        require(Z2 > 0 and marked > 0, f"{where}: interacting traces are not strictly positive")
    if r["rejected"]:
        require(R > 0, f"{where}: no P0 loss despite omitted electric currents")
    if r["retained"] == 0:
        require(geom.name == "two-site", f"{where}: empty P0 sector outside the collapsed control")
        require(Z2P0 == 0 and R == Z2, f"{where}: empty P0 sector is inconsistent")

    # Trace loss: (1-eps0)^2 Z2 <= Tr[(P0 A P0)^2] <= (1-eps0) Z2, with kept = Tr[P0 A^2].
    kept = Z2 - R
    require(kept * kept <= Z2P0 * Z2 <= kept * Z2, f"{where}: trace-loss inequality fails")
    # Ordered overlapping certificate for V = P+ P0, where V*V = P0/2.
    eps0 = Fraction(R, Z2)
    eps_plus = (1 - Fraction(marked, Z2)) / 2
    d2 = 1 - (1 - eps0) / 2
    union = 4 * (eps0 + eps_plus)            # sequential quantum union bound
    compressed = Fraction(Z2P0, 4)           # true Tr[(V A V*)^2]
    require(0 <= eps_plus <= 1, f"{where}: eps_plus outside [0, 1]")
    require(d2 <= union, f"{where}: sequential union bound fails")
    require(compressed >= (1 - d2) ** 2 * Z2, f"{where}: compressed trace certificate fails")
    if union < 1:
        require(compressed >= (1 - union) ** 2 * Z2, f"{where}: union certificate fails")


def compute_stage1(basis_kind, mutant=None):
    results = []
    for spec in GEOMETRIES:
        is_cube = spec["name"] == "cube"
        geom = Geometry(spec, basis_kind,
                        omit_periodic_plaquette=(mutant == "omit-plaquette" and is_cube))
        geom.validate()
        require(MODULUS_PRODUCT > 1 << (spec["cycle_dim"] + 4 * 3 * geom.n_links),
                f"{geom.name}: modulus product below the p<=4 trace bound")
        w_coord = geom.coordinate(geom.marked)
        for coupling in COUPLINGS:
            start = time.perf_counter()
            sectors = [s for s in SECTORS
                       if not (mutant == "omit-sector" and is_cube and s == SECTORS[-1])]
            m = magnetic_coefficients(geom, coupling)
            m2_hat = fwht([c * c for c in m])
            h_hat = fwht([m[c] * m[c ^ w_coord] for c in range(len(m))])
            records = {s: stage1_sector(geom, m, m2_hat, h_hat, w_coord, s) for s in sectors}
            check_completeness(geom, coupling, m, records)
            for sector in SECTORS:
                check_record(geom, coupling, sector, records[sector])
                results.append((geom.name, coupling, sector, records[sector]))
            log(f"# stage1 {geom.name} {coupling}: {time.perf_counter() - start:.2f} s")
    return results


def modular_rows(results):
    rows = []
    for name, coupling, sector, r in results:
        for p in PRIMES:
            fields = [str(r[key] % p) for key in RECORD_FIELDS]
            rows.append(" ".join(["sector", name, coupling, str(sector), str(p),
                                  str(r["dimension"])] + fields))
    require(len(rows) == EXPECTED_STAGE1_ROWS, f"{len(rows)} stage1 rows")
    return rows


def integer_rows(results):
    return [" ".join(["sector", name, coupling, str(sector), "integer", str(r["dimension"])]
                     + [str(r[key]) for key in RECORD_FIELDS])
            for name, coupling, sector, r in results]


def read_rows(path):
    with open(path, encoding="utf-8") as handle:
        lines = handle.read().split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    return lines


def compare_rows(ours, theirs):
    require(len(theirs) == len(ours), f"row count {len(theirs)} != {len(ours)}")
    for i, (a, b) in enumerate(zip(ours, theirs)):
        require(a == b, f"row {i + 1} differs: expected {a!r}, got {b!r}")


def perturb_one_residue(rows):
    out = list(rows)
    for i, row in enumerate(out):
        fields = row.split(" ")
        if fields[1] == "cube" and fields[2] == "interacting":
            p = int(fields[4])
            fields[-1] = str((int(fields[-1]) + 1) % p)
            out[i] = " ".join(fields)
            return out
    raise SelfCheckError("no cube interacting row to perturb")


# ----------------------------------------------------------------------------- stage II
class DirectXorConvolution:
    """Direct (g * f)(x) = sum_u g(u) f(x ^ u) mod p, one output at a time (no transform)."""

    def __init__(self, f, modulus):
        n = len(f)
        self.modulus = modulus
        self.low_bits = (n.bit_length() - 1) // 2
        self.block = 1 << self.low_bits
        self.blocks = n >> self.low_bits
        S = self.block
        fm = [v % modulus for v in f]
        # shifted[a][j][i] = f[j*S + (i ^ a)]
        self.shifted = [[[fm[j * S + (i ^ a)] for i in range(S)] for j in range(self.blocks)]
                        for a in range(S)]

    def split(self, g):
        S = self.block
        return [[v % self.modulus for v in g[j * S:(j + 1) * S]] for j in range(self.blocks)]

    def at(self, g_blocks, x):
        high, low = x >> self.low_bits, x & (self.block - 1)
        rows = self.shifted[low]
        total = 0
        for j, g_block in enumerate(g_blocks):
            total += sum(map(mul, g_block, rows[high ^ j]))
        return total % self.modulus


def run_sample(basis_kind, sectors):
    spec = next(s for s in GEOMETRIES if s["name"] == "cube")
    geom = Geometry(spec, basis_kind).validate()
    p = PRIMES[0]
    m = magnetic_coefficients(geom, "interacting")
    n = len(m)
    w = geom.marked
    w_next = geom.plaquette_mask(geom.shift(0, Z), (X, Y))
    require(w_next != w and w_next in geom.boundaries and w_next & w == 0,
            "translated xy plaquette is wrong")
    differences = (0, w, w ^ w_next)
    rows, direct_terms = [], 0
    start = time.perf_counter()
    for sector in sectors:
        require(sector in SECTORS, f"sector {sector} is not registered")
        t0 = time.perf_counter()
        d, d0 = electric_weights(geom, geom.sector_states(sector))
        direct = {"full": DirectXorConvolution(d, p), "p0": DirectXorConvolution(d0, p)}
        for v in differences:
            vc = geom.coordinate(v)
            g = [m[c] * m[c ^ vc] for c in range(n)]
            g_hat = fwht(g)
            contributions = []
            for case, f in (("full", d), ("p0", d0)):
                engine = direct[case]
                g_blocks = engine.split(g)
                residue = 0
                for x in range(n):
                    weight = f[x] * f[x ^ vc]
                    if weight:
                        value = engine.at(g_blocks, x)
                        residue = (residue + weight * value * value) % p
                        direct_terms += n
                transformed = convolve_with_transform(g_hat, f)
                exact = sum(f[x] * f[x ^ vc] * transformed[x] ** 2 for x in range(n))
                require(exact % p == residue,
                        f"sample sector {sector} difference {v} {case}: direct != transform")
                contributions.append(residue)
            rows.append(f"sample cube interacting {sector} {p} {v} "
                        f"{contributions[0]} {contributions[1]}")
        log(f"# sample sector {sector}: {time.perf_counter() - t0:.1f} s")
    elapsed = time.perf_counter() - start
    rss_mib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    per_difference = elapsed / max(1, len(sectors) * len(differences))
    log(f"# sample: {elapsed:.1f} s, {direct_terms} direct multiply-adds, "
        f"{direct_terms / max(elapsed, 1e-9):.3e} per s, max RSS {rss_mib:.1f} MiB")
    log(f"# sample: CPU direct extrapolation for all {n} differences x 8 sectors "
        f"{per_difference * n * 8:.3e} s (CPU timing note only, not a GPU claim)")
    return rows


# ----------------------------------------------------------------------------- CLI
def main(argv=None):
    parser = argparse.ArgumentParser(description="YM-R435 independent exact CPU reader")
    parser.add_argument("mode", nargs="?", default="stage1", choices=("stage1", "integer", "sample"))
    parser.add_argument("--basis", choices=("plaquette", "mixed"), default="plaquette")
    parser.add_argument("--compare", metavar="FILE")
    parser.add_argument("--mutant", choices=("omit-plaquette", "omit-sector", "perturb-residue"))
    parser.add_argument("--sectors", type=int, nargs="+", default=list(SECTORS))
    args = parser.parse_args(argv)
    if args.compare and args.mode != "stage1":
        parser.error("--compare requires stage1 mode")
    if args.mutant and args.mode == "sample":
        parser.error("mutants apply to stage1/integer modes")
    if args.mutant == "perturb-residue" and args.mode != "stage1":
        parser.error("perturb-residue requires stage1 mode")

    try:
        check_primes()
        if args.mode == "sample":
            rows = run_sample(args.basis, args.sectors)
            print("\n".join(rows))
            return 0

        if args.mutant in ("omit-plaquette", "omit-sector"):
            try:
                compute_stage1(args.basis, mutant=args.mutant)
            except SelfCheckError as err:
                print(f"mutant {args.mutant} rejected")
                log(f"# mutant {args.mutant}: {err}")
                return 0
            print(f"mutant {args.mutant} accepted")
            return 1

        results = compute_stage1(args.basis)
        if args.mode == "integer":
            print("\n".join(integer_rows(results)))
            return 0
        rows = modular_rows(results)

        if args.mutant == "perturb-residue":
            reference = rows
            if args.compare:
                reference = read_rows(args.compare)
                compare_rows(rows, reference)        # genuine comparison first
            try:
                compare_rows(rows, perturb_one_residue(reference))
            except SelfCheckError as err:
                print("mutant perturb-residue rejected")
                log(f"# mutant perturb-residue: {err}")
                return 0
            print("mutant perturb-residue accepted")
            return 1

        if args.compare:
            compare_rows(rows, read_rows(args.compare))
            log(f"# compare: {len(rows)} rows identical")
            return 0
        print("\n".join(rows))
        return 0
    except SelfCheckError as err:
        log(f"# self-check failed: {err}")
        return 2


if __name__ == "__main__":
    sys.exit(main())
