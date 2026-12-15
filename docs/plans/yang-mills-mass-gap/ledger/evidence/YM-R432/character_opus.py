#!/usr/bin/env python3
"""YM-R432 independent character reader.

Builds the R432 finite symmetric transfer S = h K h directly in the gauge-even Z2
character (Walsh mask) basis. The indexed spatial faces, the gauge-even masks and
the center sectors all come from the lattice geometry. The reader computes exact
traces, raw insertion readings and Q(sqrt 41) moment rows. Only after these
computations does it check the frozen hand predictions of the design, as
assertions. Then it prints the 74 rows of the frozen schema, one JSON array per
line. Uses the standard library only, with no floating point and no orbit code.
"""

import json
import sys
from fractions import Fraction as F
from itertools import product
from math import isqrt

# ----------------------------------------------------------------------------
# Registered inputs (geometry and couplings of the main fixture)
# ----------------------------------------------------------------------------
PERIODS = (1, 1, 2)          # spatial periods (x, y, z)
AXES = "xyz"
U_SPATIAL = F(1, 2)          # spatial plaquette weight at holonomy -1 (holonomy +1 -> 1)
V_TEMPORAL = F(1, 3)         # temporal plaquette weight at holonomy -1 (holonomy +1 -> 1)
M_PERIOD = 6                 # total exponent M in Tr(S^M)
POWERS = (1, 2, 6)
RAW_K = (1, 2, 3)
SECTORS = list(product((0, 1), repeat=3))
RAW_LABELS = ("ex", "z", "mixed", "reverse", "reverse_adjoint")
MOMENT_LABELS = ("mixed", "both", "d_only")


def popcount(n):
    return bin(n).count("1")


def parity(n):
    return popcount(n) & 1


def sgn(x):
    if isinstance(x, Q41):
        return x.sign()
    return (x > 0) - (x < 0)


def rational_sqrt(x):
    """Exact square root of a nonnegative rational, or None if it is not a square."""
    x = F(x)
    if x < 0:
        return None
    n, d = x.numerator, x.denominator
    rn, rd = isqrt(n), isqrt(d)
    if rn * rn == n and rd * rd == d:
        return F(rn, rd)
    return None


# ----------------------------------------------------------------------------
# A small exact arithmetic layer for Q(sqrt 41): elements a + b*sqrt(41)
# ----------------------------------------------------------------------------
def _frac(x):
    if isinstance(x, F):
        return x
    if isinstance(x, int):
        return F(x)
    raise TypeError("Q41 parts must be int or Fraction, got %r" % (type(x),))


class Q41:
    """Exact element a + b*sqrt(41) with Fraction parts a, b."""

    __slots__ = ("a", "b")
    __hash__ = None

    def __init__(self, a=0, b=0):
        self.a = _frac(a)
        self.b = _frac(b)

    @staticmethod
    def lift(x):
        if isinstance(x, Q41):
            return x
        if isinstance(x, (int, F)):
            return Q41(x, 0)
        return NotImplemented

    # ring operations
    def __add__(self, o):
        o = Q41.lift(o)
        if o is NotImplemented:
            return o
        return Q41(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __neg__(self):
        return Q41(-self.a, -self.b)

    def __sub__(self, o):
        o = Q41.lift(o)
        if o is NotImplemented:
            return o
        return Q41(self.a - o.a, self.b - o.b)

    def __rsub__(self, o):
        o = Q41.lift(o)
        if o is NotImplemented:
            return o
        return o - self

    def __mul__(self, o):
        o = Q41.lift(o)
        if o is NotImplemented:
            return o
        return Q41(self.a * o.a + 41 * self.b * o.b, self.a * o.b + self.b * o.a)

    __rmul__ = __mul__

    def conj(self):
        """Galois conjugate a - b*sqrt(41)."""
        return Q41(self.a, -self.b)

    def norm(self):
        return self.a * self.a - 41 * self.b * self.b

    def inv(self):
        n = self.norm()
        if n == 0:  # 41 is not a rational square, so only zero has norm zero
            raise ZeroDivisionError("inverse of zero in Q(sqrt 41)")
        return Q41(self.a / n, -self.b / n)

    def __truediv__(self, o):
        o = Q41.lift(o)
        if o is NotImplemented:
            return o
        return self * o.inv()

    def __rtruediv__(self, o):
        o = Q41.lift(o)
        if o is NotImplemented:
            return o
        return o * self.inv()

    def __pow__(self, n):
        if not (isinstance(n, int) and n >= 0):
            raise ValueError("only nonnegative integer powers")
        r = Q41(1)
        for _ in range(n):
            r = r * self
        return r

    # exact order (real embedding with sqrt(41) > 0)
    def sign(self):
        sa = (self.a > 0) - (self.a < 0)
        sb = (self.b > 0) - (self.b < 0)
        if sb == 0:
            return sa
        if sa == 0 or sa == sb:
            return sb
        # opposite signs: compare a^2 with 41 b^2 (never equal for nonzero b)
        return sa if self.a * self.a > 41 * self.b * self.b else sb

    def __eq__(self, o):
        o = Q41.lift(o)
        if o is NotImplemented:
            return o
        return self.a == o.a and self.b == o.b

    def __ne__(self, o):
        r = self.__eq__(o)
        return r if r is NotImplemented else not r

    def __lt__(self, o):
        return (self - o).sign() < 0

    def __le__(self, o):
        return (self - o).sign() <= 0

    def __gt__(self, o):
        return (self - o).sign() > 0

    def __ge__(self, o):
        return (self - o).sign() >= 0

    def __abs__(self):
        return -self if self.sign() < 0 else self

    def is_rational(self):
        return self.b == 0

    def as_strings(self):
        return [str(self.a), str(self.b)]

    def __repr__(self):
        return "Q41(%s, %s)" % (self.a, self.b)


Q0 = Q41(0)
Q1 = Q41(1)


# ----------------------------------------------------------------------------
# Exact rational matrices (lists of lists of Fractions)
# ----------------------------------------------------------------------------
def zeros(n, m):
    return [[F(0)] * m for _ in range(n)]


def eye(n):
    A = zeros(n, n)
    for i in range(n):
        A[i][i] = F(1)
    return A


def matmul(A, B):
    n, inner, m = len(A), len(B), len(B[0])
    C = zeros(n, m)
    for i in range(n):
        Ai, Ci = A[i], C[i]
        for k in range(inner):
            a = Ai[k]
            if a:
                Bk = B[k]
                for j in range(m):
                    bkj = Bk[j]
                    if bkj:
                        Ci[j] += a * bkj
    return C


def transpose(A):
    return [list(r) for r in zip(*A)]


def mat_add(A, B):
    return [[x + y for x, y in zip(ra, rb)] for ra, rb in zip(A, B)]


def mat_sub(A, B):
    return [[x - y for x, y in zip(ra, rb)] for ra, rb in zip(A, B)]


def mat_scale(c, A):
    return [[c * x for x in r] for r in A]


def mat_eq(A, B):
    return len(A) == len(B) and all(
        len(ra) == len(rb) and all(x == y for x, y in zip(ra, rb)) for ra, rb in zip(A, B))


def diag_matrix(d):
    A = zeros(len(d), len(d))
    for i, x in enumerate(d):
        A[i][i] = F(x)
    return A


def trace(A):
    return sum((A[i][i] for i in range(len(A))), F(0))


def trace_of_product(A, B):
    n = len(A)
    t = F(0)
    for i in range(n):
        Ai = A[i]
        for j in range(n):
            if Ai[j] and B[j][i]:
                t += Ai[j] * B[j][i]
    return t


def mat_power_list(S, top):
    pw = [eye(len(S))]
    for _ in range(top):
        pw.append(matmul(pw[-1], S))
    return pw


# Rational matrix acting on Q(sqrt 41) vectors
def matvec_q(A, v):
    out = []
    for row in A:
        ra, rb = F(0), F(0)
        for x, y in zip(row, v):
            if x:
                ra += x * y.a
                rb += x * y.b
        out.append(Q41(ra, rb))
    return out


def dot_q(v, w):
    """Probability-Haar inner product in the orthonormal character basis (real field)."""
    ra, rb = F(0), F(0)
    for x, y in zip(v, w):
        p = x * y
        ra += p.a
        rb += p.b
    return Q41(ra, rb)


def scale_q(c, v):
    return [c * x for x in v]


def vec_eq(v, w):
    return len(v) == len(w) and all(x == y for x, y in zip(v, w))


# Small Q(sqrt 41) matrices for the dictionary checks
def qmat_mul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(len(B))), Q0)
             for j in range(len(B[0]))] for i in range(len(A))]


def qmat_inv2(A):
    det = A[0][0] * A[1][1] - A[0][1] * A[1][0]
    di = det.inv()
    return [[A[1][1] * di, -A[0][1] * di], [-A[1][0] * di, A[0][0] * di]]


# ----------------------------------------------------------------------------
# Lattice geometry: sites, indexed links, faces, gauge parity, center seams
# ----------------------------------------------------------------------------
class Lattice:
    def __init__(self, periods):
        self.periods = periods
        self.sites = list(product(*(range(L) for L in periods)))
        self.site_index = {c: i for i, c in enumerate(self.sites)}
        # Site-major axis order: link index = 3*site + axis; entries (name, start, end, axis).
        self.links = []
        for s in range(len(self.sites)):
            for mu in range(3):
                self.links.append(("%s%d" % (AXES[mu], s), s, self.step(s, mu), mu))
        self.nlinks = len(self.links)
        self.bit = {name: 1 << i for i, (name, _, _, _) in enumerate(self.links)}

    def step(self, s, mu):
        c = list(self.sites[s])
        c[mu] = (c[mu] + 1) % self.periods[mu]
        return self.site_index[tuple(c)]

    @staticmethod
    def link(s, mu):
        return 3 * s + mu

    def faces(self):
        """All indexed positive spatial plaquettes (site-major; planes xy, xz, yz).

        The Z2 holonomy mask is the XOR of the four boundary link indicators.
        """
        out = []
        for s in range(len(self.sites)):
            for mu, nu in ((0, 1), (0, 2), (1, 2)):
                path = (self.link(s, mu), self.link(self.step(s, mu), nu),
                        self.link(self.step(s, nu), mu), self.link(s, nu))
                mask = 0
                for l in path:
                    mask ^= 1 << l
                out.append(("%s%s@%d" % (AXES[mu], AXES[nu], s), mask))
        return out

    def endpoint_incidence(self, m, site):
        inc = 0
        for i, (_, a, b, _) in enumerate(self.links):
            if (m >> i) & 1:
                inc += (a == site) + (b == site)
        return inc

    def gauge_even(self, m):
        return all(self.endpoint_incidence(m, s) % 2 == 0 for s in range(len(self.sites)))

    def gauge_flip_set(self, site):
        """Links whose value flips under the Z2 gauge transformation -1 at `site` only."""
        mask = 0
        for i, (_, a, b, _) in enumerate(self.links):
            if ((a == site) + (b == site)) % 2:
                mask |= 1 << i
        return mask

    def seam(self, mu, coord):
        """Axis-mu links crossing the plane between coordinate `coord` and coord+1."""
        mask = 0
        for s, c in enumerate(self.sites):
            if c[mu] == coord:
                mask |= 1 << self.link(s, mu)
        return mask

    def center_bits(self, m):
        return tuple(parity(m & self.seam(mu, self.periods[mu] - 1)) for mu in range(3))

    def axis_group(self, mu):
        mask = 0
        for i, (_, _, _, ax) in enumerate(self.links):
            if ax == mu:
                mask |= 1 << i
        return mask


def spatial_weight_config(faces, c):
    """Wilson spatial weight of a link configuration c (bit set = link value -1)."""
    w = F(1)
    for _, mask in faces:
        if parity(c & mask):
            w *= U_SPATIAL
    return w


def pair_indicators(lat, c):
    b = lat.bit
    dx = parity(c & (b["x0"] | b["x1"]))
    dy = parity(c & (b["y0"] | b["y1"]))
    return dx, dy


def geometry_ok(lat, faces):
    """Input geometry check: six indexed faces with the registered repetitions and weight."""
    b = lat.bit
    xp, yp = b["x0"] | b["x1"], b["y0"] | b["y1"]
    if len(faces) != 6:
        return False
    if sorted(m for _, m in faces) != sorted([0, 0, xp, xp, yp, yp]):
        return False
    for c in range(1 << lat.nlinks):
        dx, dy = pair_indicators(lat, c)
        if spatial_weight_config(faces, c) != U_SPATIAL ** (2 * dx + 2 * dy):
            return False
    return True


# ----------------------------------------------------------------------------
# Character space and transfer construction
# ----------------------------------------------------------------------------
class CharSpace:
    def __init__(self, basis):
        self.basis = list(basis)
        self.index = {m: i for i, m in enumerate(self.basis)}
        self.n = len(self.basis)

    def shift(self, D):
        """Multiplication by the character of mask D: e_m -> e_{m XOR D} (exact, signed +1)."""
        A = zeros(self.n, self.n)
        for i, m in enumerate(self.basis):
            A[self.index[m ^ D]][i] += F(1)
        return A


def face_factor(space, D):
    """Single face weight w(sigma)=alpha+beta*sigma as alpha*I + beta*S_D."""
    alpha = (1 + U_SPATIAL) / 2
    beta = (1 - U_SPATIAL) / 2
    A = zeros(space.n, space.n)
    for i, m in enumerate(space.basis):
        A[i][i] += alpha
        A[space.index[m ^ D]][i] += beta
    return A


def build_transfer(space, faces):
    n = space.n
    # Temporal kernel: per-link weight 1 (agree) or V (flip), normalized so that the
    # constant character has eigenvalue one. It is diagonal on characters.
    w_agree, w_flip = F(1), V_TEMPORAL
    kappa = (w_agree - w_flip) / (w_agree + w_flip)
    K = zeros(n, n)
    for i, m in enumerate(space.basis):
        K[i][i] = kappa ** popcount(m)
    # Collect the repeated spatial face factors by mask, then take the square root.
    counts, order = {}, []
    for _, mask in faces:
        if mask not in counts:
            counts[mask] = 0
            order.append(mask)
        counts[mask] += 1
    Wsp = eye(n)
    h = eye(n)
    for D in order:
        Fd = face_factor(space, D)
        for _ in range(counts[D]):
            Wsp = matmul(Fd, Wsp)
        if D == 0:
            if not mat_eq(Fd, eye(n)):
                raise AssertionError("identity face factor is not the identity")
            continue
        if counts[D] % 2:
            raise ValueError("face mask %d has odd multiplicity %d: no exact square root"
                             % (D, counts[D]))
        for _ in range(counts[D] // 2):
            h = matmul(Fd, h)
    if not mat_eq(matmul(h, h), Wsp):
        raise AssertionError("h^2 differs from the collected spatial weight")
    S = matmul(matmul(h, K), h)
    return {"K": K, "h": h, "W": Wsp, "S": S, "kappa": kappa}


def eig_block(B):
    """Exact eigenvalues (largest first) of a 1x1 or symmetric 2x2 rational block."""
    if len(B) == 1:
        return [Q41(B[0][0])]
    assert len(B) == 2 and B[0][1] == B[1][0]
    t = B[0][0] + B[1][1]
    det = B[0][0] * B[1][1] - B[0][1] * B[1][0]
    disc = t * t - 4 * det
    r = rational_sqrt(disc)
    if r is not None:
        return [Q41((t + r) / 2), Q41((t - r) / 2)]
    r = rational_sqrt(disc / 41)
    if r is None:
        raise ValueError("block eigenvalues are outside Q(sqrt 41)")
    return [Q41(t / 2, r / 2), Q41(t / 2, -r / 2)]


def qmax(values):
    best = values[0]
    for v in values[1:]:
        if v > best:
            best = v
    return best


# ----------------------------------------------------------------------------
# Main computation
# ----------------------------------------------------------------------------
def main():
    lat = Lattice(PERIODS)
    b = lat.bit
    X_PAIR = b["x0"] | b["x1"]
    Y_PAIR = b["y0"] | b["y1"]
    Z_PAIR = b["z0"] | b["z1"]
    NCONF = 1 << lat.nlinks

    # ---- geometry facts derived from the lattice ----------------------------
    assert [name for name, _, _, _ in lat.links] == ["x0", "y0", "z0", "x1", "y1", "z1"]
    for name, s, t, mu in lat.links:
        if mu in (0, 1):
            assert s == t, "x and y links must be self-loops"
    _, z0s, z0t, _ = lat.links[lat.link(0, 2)]
    _, z1s, z1t, _ = lat.links[lat.link(1, 2)]
    assert z0s != z0t and {z0s, z0t} == {z1s, z1t}
    assert lat.gauge_flip_set(0) == Z_PAIR == lat.gauge_flip_set(1)

    faces = lat.faces()
    assert geometry_ok(lat, faces), "input geometry check failed"
    face_masks = dict(faces)
    assert face_masks["xy@0"] == 0 and face_masks["xy@1"] == 0
    assert face_masks["xz@0"] == X_PAIR and face_masks["xz@1"] == X_PAIR
    assert face_masks["yz@0"] == Y_PAIR and face_masks["yz@1"] == Y_PAIR

    basis = [m for m in range(NCONF) if lat.gauge_even(m)]
    assert len(basis) == 32
    assert all(lat.gauge_even(m) == (bool(m & b["z0"]) == bool(m & b["z1"]))
               for m in range(NCONF))
    # Center charges do not depend on the seam position on gauge-even masks.
    for m in basis:
        for mu in range(3):
            ref = parity(m & lat.seam(mu, PERIODS[mu] - 1))
            for coord in range(PERIODS[mu]):
                assert parity(m & lat.seam(mu, coord)) == ref

    space = CharSpace(basis)
    n = space.n
    T = build_transfer(space, faces)
    K, h, S = T["K"], T["h"], T["S"]
    assert T["kappa"] == F(1, 2)
    for i, m in enumerate(basis):
        assert K[i][i] == F(1, 2 ** popcount(m))

    # Independent check of the collected spatial weight and its square root as
    # multiplication operators: entry (n, m) equals the Walsh coefficient at n XOR m.
    w_vals, h_vals = [], []
    for c in range(NCONF):
        dx, dy = pair_indicators(lat, c)
        w_vals.append(spatial_weight_config(faces, c))
        h_vals.append(F(1, 2) ** (dx + dy))
        assert h_vals[-1] * h_vals[-1] == w_vals[-1]

    def walsh(vals):
        return [sum((vals[c] * (1 - 2 * parity(c & D)) for c in range(NCONF)), F(0)) / NCONF
                for D in range(NCONF)]

    w_hat, h_hat = walsh(w_vals), walsh(h_vals)
    for D in range(NCONF):
        if not lat.gauge_even(D):
            assert w_hat[D] == 0 and h_hat[D] == 0
    for i, mi in enumerate(basis):
        for j, mj in enumerate(basis):
            assert T["W"][i][j] == w_hat[mi ^ mj]
            assert h[i][j] == h_hat[mi ^ mj]
    # S is positive semidefinite: h symmetric, K diagonal with positive entries.
    assert mat_eq(h, transpose(h)) and mat_eq(S, transpose(S))
    assert all(K[i][i] > 0 for i in range(n))

    # ---- center sectors through the center-group projector ------------------
    bits_of = [lat.center_bits(m) for m in basis]
    projectors = {}
    for sigma in SECTORS:
        diag = []
        for bits in bits_of:
            tot = 0
            for g in product((0, 1), repeat=3):
                char_sigma = (-1) ** sum(gi * si for gi, si in zip(g, sigma))
                action = (-1) ** sum(gi * bi for gi, bi in zip(g, bits))
                tot += char_sigma * action
            diag.append(F(tot, 8))
        assert all(x in (0, 1) for x in diag)
        projectors[sigma] = diag
    assert all(sum(projectors[s][i] for s in SECTORS) == 1 for i in range(n))
    for i in range(n):
        for j in range(n):
            if S[i][j]:
                assert bits_of[i] == bits_of[j], "S must preserve center sectors"
    dims = {}
    for sigma in SECTORS:
        dsum = sum(projectors[sigma], F(0))
        assert dsum.denominator == 1
        dims[sigma] = int(dsum)

    Spow = mat_power_list(S, M_PERIOD)
    sector_tr = {sigma: {p: sum((projectors[sigma][i] * Spow[p][i][i] for i in range(n)), F(0))
                         for p in POWERS} for sigma in SECTORS}
    full_tr = {p: trace(Spow[p]) for p in POWERS}
    for p in POWERS:
        assert full_tr[p] == sum((sector_tr[s][p] for s in SECTORS), F(0))

    # ---- factor structure: per-axis characters built from the same rules -------
    groups = [lat.axis_group(mu) for mu in range(3)]
    for _, mask in faces:
        if mask:
            assert sum(1 for G in groups if mask & ~G == 0) == 1
    fspaces, fT = [], []
    for mu in range(3):
        fb = [m for m in basis if m & ~groups[mu] == 0]
        fs = CharSpace(fb)
        ff = [f for f in faces if f[1] and (f[1] & ~groups[mu]) == 0]
        fspaces.append(fs)
        fT.append(build_transfer(fs, ff))
    assert [fs.n for fs in fspaces] == [4, 4, 2]
    for i, mi in enumerate(basis):
        for j, mj in enumerate(basis):
            prod_entry = F(1)
            for mu in range(3):
                fs = fspaces[mu]
                prod_entry *= fT[mu]["S"][fs.index[mi & groups[mu]]][fs.index[mj & groups[mu]]]
            assert S[i][j] == prod_entry, "S does not factor over the axes"

    factor_blocks = []
    for mu in range(3):
        fs, fS = fspaces[mu], fT[mu]["S"]
        fbits = [lat.center_bits(m)[mu] for m in fs.basis]
        for i in range(fs.n):
            for j in range(fs.n):
                if fS[i][j]:
                    assert fbits[i] == fbits[j]
        blocks = []
        for beta in (0, 1):
            masks = [m for m, bt in zip(fs.basis, fbits) if bt == beta]
            idx = [fs.index[m] for m in masks]
            B = [[fS[i][j] for j in idx] for i in idx]
            blocks.append((beta, masks, B, eig_block(B)))
        factor_blocks.append(blocks)

    # Spectrum predicted from the factors, checked against the full sector traces.
    spectrum = []
    for choice in product(*[[(beta, ev) for beta, _, _, evs in factor_blocks[mu] for ev in evs]
                            for mu in range(3)]):
        val = Q1
        for _, ev in choice:
            val = val * ev
        spectrum.append((tuple(beta for beta, _ in choice), val))
    assert len(spectrum) == 32
    for sigma in SECTORS:
        for p in POWERS:
            tot = Q0
            for sec, val in spectrum:
                if sec == sigma:
                    tot = tot + val ** p
            assert tot == sector_tr[sigma][p]

    # ---- vacuum: candidate from the factors, certified on the full S -------------
    x_even_masks, x_even_block, x_even_eigs = factor_blocks[0][0][1:]
    y_even_masks, y_even_block, y_even_eigs = factor_blocks[1][0][1:]
    z_even_masks = factor_blocks[2][0][1]
    assert x_even_masks == [0, X_PAIR] and y_even_masks == [0, Y_PAIR] and z_even_masks == [0]
    lam_p, lam_m = x_even_eigs
    assert y_even_eigs[0] == lam_p and y_even_eigs[1] == lam_m
    Lambda = qmax([val for _, val in spectrum])
    assert sum(1 for _, val in spectrum if val == Lambda) == 1

    # Stated dictionary vectors in the symmetric physical character basis (const, pair).
    u_plus = [Q41(5), Q41(-4, 1)]
    u_minus = [Q41(4, -1), Q41(5)]
    for B in (x_even_block, y_even_block):
        assert vec_eq(matvec_q(B, u_plus), scale_q(lam_p, u_plus))
        assert vec_eq(matvec_q(B, u_minus), scale_q(lam_m, u_minus))

    def tensor_vec(fx, fy, fz):
        out = []
        for m in basis:
            out.append(fx.get(m & groups[0], Q0) * fy.get(m & groups[1], Q0)
                       * fz.get(m & groups[2], Q0))
        return out

    ux_p, ux_m = dict(zip(x_even_masks, u_plus)), dict(zip(x_even_masks, u_minus))
    uy_p, uy_m = dict(zip(y_even_masks, u_plus)), dict(zip(y_even_masks, u_minus))
    z_plus = {0: Q1}
    w_vac = tensor_vec(ux_p, uy_p, z_plus)
    v_a = tensor_vec(ux_m, uy_p, z_plus)
    v_d = tensor_vec(ux_m, uy_m, z_plus)
    assert vec_eq(matvec_q(S, w_vac), scale_q(Lambda, w_vac))
    assert all(x >= 0 for x in w_vac)
    # Maximality and simplicity on the full S (PSD): trace bounds per sector.
    L6 = Lambda ** 6
    for sigma in SECTORS:
        t6 = Q41(sector_tr[sigma][6])
        if sigma == (0, 0, 0):
            assert t6 - L6 > Q0 and t6 - L6 < L6
        else:
            assert t6 < L6
    Linv = Lambda.inv()

    def apply_X(v):
        return scale_q(Linv, matvec_q(S, v))

    # ---- raw periodic R430 readings through actual matrices ------------------
    E_x = space.shift(X_PAIR)
    W_z = space.shift(Z_PAIR)
    assert all(m ^ X_PAIR in space.index and m ^ Z_PAIR in space.index for m in basis)
    mixed_op = mat_add(E_x, mat_scale(F(1, 4), W_z))
    Tz = diag_matrix([(-1) ** bits[2] for bits in bits_of])       # z center action
    I_n = eye(n)
    P_zp = mat_scale(F(1, 2), mat_add(I_n, Tz))
    P_zm = mat_scale(F(1, 2), mat_sub(I_n, Tz))
    assert mat_eq(matmul(Tz, W_z), mat_scale(F(-1), matmul(W_z, Tz)))
    rev_op = matmul(matmul(P_zp, W_z), P_zm)
    rev_adj_op = transpose(rev_op)
    assert mat_eq(rev_adj_op, matmul(matmul(P_zm, transpose(W_z)), P_zp))
    assert not mat_eq(rev_op, rev_adj_op)

    insertions = {"ex": E_x, "z": W_z, "mixed": mixed_op,
                  "reverse": rev_op, "reverse_adjoint": rev_adj_op}
    denom = trace(Spow[M_PERIOD])
    assert denom == full_tr[6]
    raw = {}
    for label in RAW_LABELS:
        A = insertions[label]
        A_star = transpose(A)
        raw[label] = {}
        for k in RAW_K:
            left = matmul(Spow[M_PERIOD - k], A_star)
            right = matmul(Spow[k], A)
            raw[label][k] = trace_of_product(left, right) / denom

    # ---- R429 moments over Q(sqrt 41) ----------------------------------------
    dictionaries = {
        "mixed": [[x + y for x, y in zip(v_a, v_d)]],
        "both": [v_a, v_d],
        "d_only": [v_d],
    }
    moments = {}
    for label in MOMENT_LABELS:
        cols = dictionaries[label]
        cur = [list(c) for c in cols]
        moments[label] = []
        for j in range(4):
            moments[label].append([[dot_q(cols[i], cur[k]) for k in range(len(cols))]
                                   for i in range(len(cols))])
            cur = [apply_X(c) for c in cur]

    # =========================================================================
    # Post-contraction assertions of the frozen design predictions
    # =========================================================================
    # Pair factors, z factor, eigenvalues.
    for blocks in factor_blocks[:2]:
        assert blocks[0][2] == [[F(37, 64), F(15, 64)], [F(15, 64), F(13, 64)]]
        assert blocks[1][2] == [[F(5, 16), F(3, 16)], [F(3, 16), F(5, 16)]]
        assert blocks[1][3][0] == F(1, 2) and blocks[1][3][1] == F(1, 8)
    assert factor_blocks[2][0][3][0] == 1 and factor_blocks[2][1][3][0] == F(1, 4)
    assert lam_p == Q41(F(25, 64), F(3, 64)) and lam_m == Q41(F(25, 64), F(-3, 64))
    assert Lambda == lam_p * lam_p
    assert dims == {sigma: 4 for sigma in SECTORS} and sum(dims.values()) == 32

    a = lam_m / lam_p
    d = a * a
    assert 64031 ** 2 < 41 * 10 ** 8 < 64032 ** 2          # 6.4031 < sqrt41 < 6.4032
    assert Q41(F(1309, 10000)) < a < Q41(F(1311, 10000))
    # Global first excitation (charged x or y) and neutral first ratio.
    rest = [(sec, val) for sec, val in spectrum if val != Lambda]
    second = qmax([val for _, val in rest])
    assert second / Lambda == Q41(F(1, 2)) / lam_p
    assert sorted(sec for sec, val in rest if val == second) == [(0, 1, 0), (1, 0, 0)]
    neutral_second = qmax([val for sec, val in rest if sec == (0, 0, 0)])
    assert neutral_second / Lambda == a
    # Noncommuting electric and magnetic control in the even x factor.
    Kx, hx = fT[0]["K"], fT[0]["h"]
    hx2 = matmul(hx, hx)
    comm = mat_sub(matmul(Kx, hx2), matmul(hx2, Kx))
    fx = fspaces[0]
    assert comm[fx.index[0]][fx.index[X_PAIR]] == F(9, 32)

    def b2(q):
        return q / (1 + q + q * q)

    def D12(C):
        return C[1] - C[2], C[2] - C[3]

    def Lval(bc, C):
        D1, D2 = D12(C)
        return bc * D1 - D2

    # Neutral multiplier E_x.
    C_ex = raw["ex"]
    D1_ex, D2_ex = D12(C_ex)
    assert D1_ex > 0 and D2_ex / D1_ex == F(64, 561)
    assert lam_p * lam_m == F(1, 16) and lam_p * lam_p + lam_m * lam_m == F(497, 1024)
    assert b2(a) == F(64, 561)
    assert sgn(Lval(b2(F(1, 8)), C_ex)) == -1
    assert Lval(F(64, 561), C_ex) == 0
    assert sgn(Lval(b2(F(1, 5)), C_ex)) == 1
    assert sgn(Lval(F(1, 8), C_ex)) == 1
    Ex_fac = fx.shift(X_PAIR)
    odd_masks = factor_blocks[0][1][1]
    ex_even = [[Ex_fac[fx.index[r]][fx.index[c]] for c in x_even_masks] for r in x_even_masks]
    ex_odd = [[Ex_fac[fx.index[r]][fx.index[c]] for c in odd_masks] for r in odd_masks]
    assert ex_even == [[0, 1], [1, 0]]
    assert matvec_q(ex_odd, [Q1, Q1]) == [Q1, Q1]
    assert matvec_q(ex_odd, [Q1, -Q1]) == [-Q1, Q1]

    # Winding multiplier W_z.
    C_z = raw["z"]
    assert [C_z[k] for k in RAW_K] == [F(1028, 4097), F(272, 4097), F(128, 4097)]
    D1_z, _ = D12(C_z)
    assert D1_z > 0
    assert sgn(Lval(b2(F(1, 5)), C_z)) == -1
    assert Lval(b2(F(1, 4)), C_z) == 0
    assert sgn(Lval(b2(F(1, 2)), C_z)) == 1
    assert Lval(b2(F(1, 5)), C_z) == F(-684, 31 * 4097)
    assert Lval(F(1, 5), C_z) == F(36, 5 * 4097)

    # Mixed multiplier E_x + W_z/4.
    C_mx = raw["mixed"]
    for k in RAW_K:
        assert C_mx[k] == C_ex[k] + C_z[k] / 16
    assert D12(C_mx)[0] > 0
    assert b2(F(1, 5)) == F(5, 31)
    assert Lval(b2(F(1, 5)), C_mx) > 0
    u_norm2 = dot_q(u_plus, u_plus)
    assert u_norm2 == dot_q(u_minus, u_minus) and dot_q(u_plus, u_minus) == 0
    off = dot_q(u_plus, matvec_q(ex_even, u_minus))
    assert off * off / (u_norm2 * u_norm2) == F(16, 41)
    Sx6 = mat_power_list(fT[0]["S"], 6)[6]
    assert (lam_p ** 6) / Q41(trace(Sx6)) > F(1, 2)
    for ev in (lam_m, Q41(F(1, 2)), Q41(F(1, 8))):
        assert ev / lam_p <= F(3, 4)
    assert D1_ex > F(21, 1000)
    assert D1_ex * (F(5, 31) - F(64, 561)) > F(8, 10000)
    assert abs(Lval(b2(F(1, 5)), C_z)) / 16 < F(4, 10000)

    # Orientation mutant and its adjoint.
    C_rv, C_ra = raw["reverse"], raw["reverse_adjoint"]
    for k in RAW_K:
        assert C_rv[k] + C_ra[k] == C_z[k]
    L_rv, L_ra = Lval(b2(F(1, 5)), C_rv), Lval(b2(F(1, 5)), C_ra)
    assert L_rv > 0
    assert (L_rv + L_ra) / 2 < 0

    # R429 interface: Gram, eigen-relations, endpoints, widths, signs.
    N2 = u_norm2 * u_norm2
    assert vec_eq(apply_X(v_a), scale_q(a, v_a)) and vec_eq(apply_X(v_d), scale_q(d, v_d))
    for j in range(4):
        Mb = moments["both"][j]
        assert Mb[0][0] == N2 * a ** j and Mb[1][1] == N2 * d ** j
        assert Mb[0][1] == 0 and Mb[1][0] == 0
        assert moments["mixed"][j][0][0] == N2 * (a ** j + d ** j)
        assert moments["d_only"][j][0][0] == N2 * d ** j

    def four_time(q, M, i=0, k=0):
        q = Q41(q)
        return (q * M[0][i][k] - (1 + 2 * q) * M[1][i][k]
                + (q + 2) * M[2][i][k] - M[3][i][k])

    def three_time(q, M, i=0, k=0):
        q = Q41(q)
        return q * M[0][i][k] - (1 + q) * M[1][i][k] + M[2][i][k]

    Mm = moments["mixed"]
    m0, m1, m2 = Mm[0][0][0], Mm[1][0][0], Mm[2][0][0]
    Y = m1 / m0
    assert Y == (a + d) / 2
    g = (m2 - m1 * m1 / m0) / m0
    Dg = (m0 - 2 * m1 + m2) / m0
    assert g == (a - d) * (a - d) / 4
    assert Dg == ((1 - a) * (1 - a) + (1 - d) * (1 - d)) / 2
    assert g < Dg / 250
    ends = {}
    for q in (F(1, 16), F(7, 100), F(1, 12)):
        fq = four_time(q, Mm) / m0
        qq = Q41(q)
        assert fq == ((qq - a) * (1 - a) * (1 - a) + (qq - d) * (1 - d) * (1 - d)) / 2
        ends[q] = (fq, fq - (1 - Y) * g, fq + Y * g)
    assert ends[F(1, 16)][2] < Q0
    assert ends[F(7, 100)][0] > Q0 and ends[F(7, 100)][1] < Q0 < ends[F(7, 100)][2]
    assert ends[F(1, 12)][1] > Q0
    assert [sgn(three_time(q, Mm)) for q in (F(1, 16), F(7, 100), F(1, 12))] == [-1, -1, 1]

    Mb = moments["both"]
    Yb = qmat_mul(qmat_inv2(Mb[0]), Mb[1])
    assert Yb[0][0] == a and Yb[1][1] == d and Yb[0][1] == 0 and Yb[1][0] == 0
    resid = qmat_mul(qmat_mul(Mb[1], qmat_inv2(Mb[0])), Mb[1])
    assert all(Mb[2][i][k] - resid[i][k] == 0 for i in range(2) for k in range(2))
    assert four_time(F(7, 100), Mb, 0, 0) < Q0
    assert four_time(F(1, 10), moments["d_only"]) > Q0
    assert four_time(F(1, 10), Mb, 0, 0) < Q0

    def vec_four_time(q, vs):
        X1 = [apply_X(v) for v in vs]
        X2 = [apply_X(v) for v in X1]
        X3 = [apply_X(v) for v in X2]
        Ms = [[[dot_q(vs[i], P[k]) for k in range(len(vs))] for i in range(len(vs))]
              for P in (vs, X1, X2, X3)]
        return [[four_time(q, Ms, i, k) for k in range(len(vs))] for i in range(len(vs))]

    neutral = [v_a, tensor_vec(ux_p, uy_m, z_plus), v_d]
    for v in neutral:
        assert dot_q(v, w_vac) == 0
    Fn = vec_four_time(F(1, 2), neutral)
    for i in range(3):
        for k in range(3):
            assert (Fn[i][k] > Q0) if i == k else (Fn[i][k] == 0)
    odd_x = dict(zip(odd_masks, [Q1, Q1]))
    odd_y = dict(zip(factor_blocks[1][1][1], [Q1, Q1]))
    charged = [tensor_vec(odd_x, uy_p, z_plus), tensor_vec(ux_p, odd_y, z_plus)]
    for v in charged:
        assert vec_eq(apply_X(v), scale_q(Q41(F(1, 2)) / lam_p, v))
        assert vec_four_time(F(1, 2), [v])[0][0] < Q0

    # Mutation controls: dropped faces and dropped sectors must fail.
    for i, (_, mask) in enumerate(faces):
        if mask == 0:
            continue
        dropped = faces[:i] + faces[i + 1:]
        assert not geometry_ok(lat, dropped)
        try:
            build_transfer(space, dropped)
        except ValueError:
            pass
        else:
            raise AssertionError("dropped face was not rejected")
    for sigma in SECTORS:
        assert dims[sigma] != 0
        for p in POWERS:
            partial = sum((sector_tr[s][p] for s in SECTORS if s != sigma), F(0))
            assert partial != full_tr[p]

    # =========================================================================
    # Emit the frozen 74-row schema
    # =========================================================================
    rows = []
    for sigma in SECTORS:
        x, y, z = sigma
        rows.append(["dimension", x, y, z, dims[sigma]])
        for p in POWERS:
            rows.append(["sector", x, y, z, p, str(sector_tr[sigma][p])])
    for p in POWERS:
        rows.append(["full", p, str(full_tr[p])])
    for label in RAW_LABELS:
        for k in RAW_K:
            rows.append(["raw", label, k, str(raw[label][k])])
    for label in MOMENT_LABELS:
        ncols = len(dictionaries[label])
        for j in range(4):
            for i in range(ncols):
                for k in range(ncols):
                    rows.append(["moment", label, j, i, k, moments[label][j][i][k].as_strings()])
    assert len(rows) == 74
    out = sys.stdout
    for row in rows:
        out.write(json.dumps(row, ensure_ascii=True) + "\n")
    out.flush()


if __name__ == "__main__":
    main()
