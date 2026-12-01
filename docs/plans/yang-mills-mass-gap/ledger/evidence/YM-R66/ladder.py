"""Exact staged-seam computations on the YM-R66 ladder. Standard library only.

Model and notation: design.md in this directory. Three independent contraction orders are implemented:
enumeration of the common configuration space (E), transfer in the time direction on the slice space (T),
and transfer along the ring on the column space (S). All weights are exact rationals; floats appear only
in logarithms and square roots of exact quantities.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import cosh, fsum, lcm, log, log1p, sqrt
from operator import mul


def flog(x):
    """Natural logarithm of a positive rational, accurate near one and for very long integers."""
    x = F(x)
    if F(1, 2) < x < 2:
        return log1p(float(x - 1))
    return log(x.numerator) - log(x.denominator)


def prod(values, start=1):
    for value in values:
        start = start * value
    return start


# ----------------------------------------------------------------------------- exact integer matrices
def to_int(matrix):
    """Rational matrix -> (integer matrix, scale) with matrix = scale * integers."""
    common = 1
    for row in matrix:
        for entry in row:
            common = lcm(common, F(entry).denominator)
    return [[int(F(entry) * common) for entry in row] for row in matrix], F(1, common)


def mm(a, b):
    columns = list(zip(*b))
    return [[sum(map(mul, row, column)) for column in columns] for row in a]


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def matpow(a, n):
    result = identity(len(a))
    for _ in range(n):
        result = mm(result, a)
    return result


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


# ----------------------------------------------------------------------------- model
class Site:
    def __init__(self, mu, eta, g):
        self.mu = [F(v) for v in mu]
        self.eta = [F(v) for v in eta]
        self.g = [[F(v) for v in row] for row in g]
        self.k = len(self.mu)
        assert sum(self.mu) == 1 and all(v > 0 for v in self.mu + self.eta)
        assert all(self.g[a][b] == self.g[b][a] > 0 for a in range(self.k) for b in range(self.k))


def sym2(a, b):
    return [[a, b], [b, a]]


def potts(k, a, b):
    return [[a if i == j else b for j in range(k)] for i in range(k)]


PREF = Site(["1/2", "1/2"], [1, 1], sym2("9/10", "1/10"))
P58 = Site(["1/4", "3/4"], [1, "1/2"], [["3/2", "1/3"], ["1/3", "5/4"]])
PB = Site(["2/3", "1/3"], ["3/4", 1], [[1, "1/2"], ["1/2", 2]])
PW = Site(["1/2", "1/2"], [1, 1], sym2("21/40", "19/40"))
P3A = Site(["1/2", "1/3", "1/6"], [1, 1, 1], potts(3, "4/5", "1/10"))
P3U = Site(["1/3", "1/3", "1/3"], [1, 1, 1], potts(3, "4/5", "1/10"))


class Ladder:
    """Slice-level tables: mu, half weight h, temporal kernel gs, one step K = h gs h."""

    def __init__(self, sites, c=1, d=1):
        self.sites = list(sites)
        self.N = N = len(self.sites)
        self.k = k = self.sites[0].k
        assert all(site.k == k for site in self.sites)
        self.bonds = [] if N == 1 else [(0, 1)] if N == 2 else [(i, (i + 1) % N) for i in range(N)]
        nb = len(self.bonds)
        self.c = [F(v) for v in (c if isinstance(c, (list, tuple)) else [c] * nb)]
        self.d = [F(v) for v in (d if isinstance(d, (list, tuple)) else [d] * nb)]
        assert len(self.c) == nb == len(self.d)
        self.slices = list(product(range(k), repeat=N))
        self.n = len(self.slices)
        self.index = {x: a for a, x in enumerate(self.slices)}
        self.mu = [prod(site.mu[v] for site, v in zip(self.sites, x)) for x in self.slices]
        self.h = [self.half(x) for x in self.slices]
        self.gs = [[self.temporal(x, y) for y in self.slices] for x in self.slices]
        self.K = [[self.h[a] * self.gs[a][b] * self.h[b] for b in range(self.n)] for a in range(self.n)]
        assert all(self.K[a][b] == self.K[b][a] for a in range(self.n) for b in range(self.n))

    def half(self, x):
        value = prod(site.eta[v] for site, v in zip(self.sites, x))
        return value * prod(cb for cb, (i, j) in zip(self.c, self.bonds) if x[i] == x[j])

    def temporal(self, x, y):
        value = prod(site.g[u][v] for site, u, v in zip(self.sites, x, y))
        k = self.k
        return value * prod(db for db, (i, j) in zip(self.d, self.bonds) if (x[i] - y[i] - x[j] + y[j]) % k == 0)

    def hybrid(self, R):
        """table[a][b] = index of the slice that equals slice a on R and slice b elsewhere."""
        R = set(R)
        return [[self.index[tuple(x[i] if i in R else y[i] for i in range(self.N))] for y in self.slices]
                for x in self.slices]

    def stages(self, order):
        return [self.hybrid(order[:j]) for j in range(self.N + 1)]


# ----------------------------------------------------------------------------- stage statistics
def stage_stats(dist):
    """dist: {(new, old): mass under W_{j-1}} with rho = new/old. Exact where possible."""
    agg = defaultdict(F)
    for (new, old), mass in dist.items():
        agg[F(new) / F(old)] += F(mass)
    total_old = sum(agg.values())
    total_new = sum(mass * rho for rho, mass in agg.items())
    q = total_new / total_old
    sw = sum(mass * 2 * rho / (1 + rho) for rho, mass in agg.items()) / (total_old + total_new)
    mean = (q - 1) / (q + 1)
    logs = {rho: flog(rho) for rho in agg}
    bc = fsum(float(mass / total_old) * sqrt(float(rho)) for rho, mass in agg.items()) / sqrt(float(q))
    upper = -fsum(float(mass / total_old) * logs[rho] for rho, mass in agg.items())
    lower = -fsum(float(mass * rho / total_new) * logs[rho] for rho, mass in agg.items())
    delta = max(abs(v) for v in logs.values())
    return {"q": q, "sw": sw, "mean": mean, "var": 1 - 2 * sw - mean * mean, "bc": bc, "U": upper, "L": lower,
            "D": -flog(q), "delta": delta, "sw_floor": 1 / (2 * cosh(delta / 2) ** 2), "rho": dict(agg),
            "p_same": agg.get(F(1), F(0)) / total_old}


# ----------------------------------------------------------------------------- method E
def enumerate_stages(lad, s, t, order):
    """Brute force over (x_0..x_s; y_0..y_{t-1}) with integer-scaled weights."""
    n, N = lad.n, lad.N
    scale_mu = lcm(*[v.denominator for v in lad.mu])
    scale_h = lcm(*[v.denominator for v in lad.h])
    scale_g = lcm(*[v.denominator for row in lad.gs for v in row])
    mu = [int(v * scale_mu) for v in lad.mu]
    h = [int(v * scale_h) for v in lad.h]
    g = [[int(v * scale_g) for v in row] for row in lad.gs]
    K = [[h[a] * g[a][b] * h[b] for b in range(n)] for a in range(n)]
    site_scale = [lcm(*[v.denominator for row in site.g for v in row]) for site in lad.sites]
    site_g = [[[int(v * sc) for v in row] for row in site.g] for site, sc in zip(lad.sites, site_scale)]
    hyb = lad.stages(order)
    sums = [0] * (N + 1)
    dists = [defaultdict(int) for _ in range(N + 1)]
    drop = [0] * (N + 1)
    nohalf = [0] * (N + 1)
    whole_drop = 0
    for fields in product(range(n), repeat=s + t + 1):
        x, y = fields[:s + 1], fields[s + 1:]
        bulk = 1
        for a in fields:
            bulk *= mu[a]
        for a, b in zip(x, x[1:]):
            bulk *= K[a][b]
        for a, b in zip(y, y[1:]):
            bulk *= K[a][b]
        xs, y0, yl = x[-1], y[0], y[-1]
        seam = [K[hyb[j][xs][yl]][y0] for j in range(N + 1)]
        sums[0] += bulk * seam[0]
        whole_drop += bulk * seam[0] * seam[N]
        for j in range(1, N + 1):
            sums[j] += bulk * seam[j]
            dists[j][(seam[j], seam[j - 1])] += bulk * seam[j - 1]
            i = order[j - 1]
            drop[j] += bulk * seam[j] * site_g[i][lad.slices[yl][i]][lad.slices[y0][i]]
            zo, zn = hyb[j - 1][xs][yl], hyb[j][xs][yl]
            nohalf[j] += bulk * h[zo] * h[y0] * g[zn][y0]
    K_scale = scale_h * scale_h * scale_g
    return {"sums": sums, "dists": dists,
            "drop": [None] + [F(drop[j], sums[j - 1] * site_scale[order[j - 1]]) for j in range(1, N + 1)],
            "nohalf": [None] + [F(nohalf[j], sums[j - 1]) for j in range(1, N + 1)],
            "whole_drop": F(whole_drop, sums[0] * K_scale)}


# ----------------------------------------------------------------------------- method T
def time_tables(lad):
    n = lad.n
    return [[lad.K[a][b] * lad.mu[b] for b in range(n)] for a in range(n)]


def frac_pow(a, n):
    ints, scale = to_int(a)
    powered = matpow(ints, n)
    factor = scale ** n
    return [[F(v) * factor for v in row] for row in powered]


def open_moment(lad, n):
    P = frac_pow(time_tables(lad), n)
    return sum(lad.mu[a] * sum(P[a]) for a in range(lad.n))


def periodic_moment(lad, t):
    return trace(frac_pow(time_tables(lad), t))


def endpoint_ratio(lad, s, t):
    return open_moment(lad, s + t) / (open_moment(lad, s) * periodic_moment(lad, t))


def transfer_stages(lad, s, t, order):
    """Stage sums and ratio distributions from the dressed vector, the periodic propagator and the seam."""
    n, N = lad.n, lad.N
    KD = time_tables(lad)
    Ps = frac_pow(KD, s)
    Pt = frac_pow(KD, t - 1)
    alpha = [lad.mu[a] * sum(Ps[a]) for a in range(n)]
    M = [[lad.mu[a] * Pt[a][b] for b in range(n)] for a in range(n)]
    hyb = lad.stages(order)
    sums = [F(0)] * (N + 1)
    dists = [defaultdict(F) for _ in range(N + 1)]
    for xs in range(n):
        for y0 in range(n):
            for yl in range(n):
                env = alpha[xs] * M[y0][yl]
                if env == 0:
                    continue
                seam = [lad.K[hyb[j][xs][yl]][y0] for j in range(N + 1)]
                sums[0] += env * seam[0]
                for j in range(1, N + 1):
                    sums[j] += env * seam[j]
                    dists[j][(seam[j], seam[j - 1])] += env * seam[j - 1]
    return {"sums": sums, "dists": dists}


# ----------------------------------------------------------------------------- method S
class Columns:
    """Column transfer: one site's whole history (x_0..x_s, y_0..y_{t-1}) is one state."""

    def __init__(self, lad, s, t):
        self.lad, self.s, self.t = lad, s, t
        self.states = list(product(range(lad.k), repeat=s + t + 1))
        self.nc = len(self.states)
        self.mX = [(a > 0) + (a < s) for a in range(s + 1)]
        self.mY = [(a > 0) + (a < t - 1) + (a == 0) for a in range(t)]
        self._site = {}
        self._bond = {}

    def source(self, state, label):
        return state[self.s] if label else state[-1]

    def site_vector(self, i, label):
        key = (i, label)
        if key not in self._site:
            site, s, t = self.lad.sites[i], self.s, self.t
            vector = []
            for state in self.states:
                x, y = state[:s + 1], state[s + 1:]
                z = self.source(state, label)
                value = prod(site.mu[v] for v in state)
                value *= prod(site.eta[v] ** m for v, m in zip(x, self.mX))
                value *= prod(site.eta[v] ** m for v, m in zip(y, self.mY))
                value *= site.eta[z] * site.g[z][y[0]]
                value *= prod(site.g[a][b] for a, b in zip(x, x[1:]))
                value *= prod(site.g[a][b] for a, b in zip(y, y[1:]))
                vector.append(value)
            self._site[key] = vector
        return self._site[key]

    def bond_matrix(self, b, label, label2):
        key = (b, label, label2)
        if key not in self._bond:
            s, k = self.s, self.lad.k
            cb, db = self.lad.c[b], self.lad.d[b]
            rows = []
            for u in self.states:
                xu, yu, zu = u[:s + 1], u[s + 1:], self.source(u, label)
                row = []
                for v in self.states:
                    xv, yv, zv = v[:s + 1], v[s + 1:], self.source(v, label2)
                    ec = sum(m for a, c2, m in zip(xu, xv, self.mX) if a == c2)
                    ec += sum(m for a, c2, m in zip(yu, yv, self.mY) if a == c2)
                    ec += zu == zv
                    ed = sum((a - a1 - c2 + c3) % k == 0 for a, a1, c2, c3 in zip(xu, xu[1:], xv, xv[1:]))
                    ed += sum((a - a1 - c2 + c3) % k == 0 for a, a1, c2, c3 in zip(yu, yu[1:], yv, yv[1:]))
                    ed += (zu - yu[0] - zv + yv[0]) % k == 0
                    row.append(cb ** ec * db ** ed)
                rows.append(row)
            self._bond[key] = rows
        return self._bond[key]

    def transfer(self, i, label, label2):
        """T[u][v] = site factor of column i in state u times the bond factor to column i+1 in state v."""
        vector = self.site_vector(i, label)
        matrix = self.bond_matrix(i, label, label2)
        return [[cu * entry for entry in row] for cu, row in zip(vector, matrix)]

    def weight(self, labels):
        """Sum of W over all configurations for the given old(0)/new(1) labels of the sites."""
        lad = self.lad
        N = lad.N
        if N == 1:
            return sum(self.site_vector(0, labels[0]))
        if N == 2:
            c0, c1 = self.site_vector(0, labels[0]), self.site_vector(1, labels[1])
            P = self.bond_matrix(0, labels[0], labels[1])
            return sum(c0[u] * P[u][v] * c1[v] for u in range(self.nc) for v in range(self.nc))
        acc, scale = None, F(1)
        for i in range(N):
            ints, sc = to_int(self.transfer(i, labels[i], labels[(i + 1) % N]))
            acc = ints if acc is None else mm(acc, ints)
            scale *= sc
        return trace(acc) * scale


def column_stage_sums(lad, s, t, order):
    cols = Columns(lad, s, t)
    sums = []
    for j in range(lad.N + 1):
        labels = [int(i in order[:j]) for i in range(lad.N)]
        sums.append(cols.weight(labels))
    return sums
