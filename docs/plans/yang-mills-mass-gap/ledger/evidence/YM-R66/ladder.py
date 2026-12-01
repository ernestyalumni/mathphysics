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


# ----------------------------------------------------------------------------- temporal windows (method T)
def window_stage_blocks(lad, s, t, order, w, T=None):
    """Slice-level blocks of half-width w around the seam (design.md, C2 and C3).

    Block: slices x_{s-w+1..s}, y_{0..w-1}, y_{t-w..t-1}. Boundary datum (xi, ups, ups') =
    (x_{s-w}, y_w, y_{t-w-1}). For each stage j returns the exact conditional ratio r_j on the boundary
    space, its law under the stage measure j-1 at loop length t (and T), and derived quantities.
    """
    n, N = lad.n, lad.N
    assert 0 <= w <= s and t >= 2 * w + 2
    KD = time_tables(lad)
    Xp = frac_pow(KD, w)
    Yn = [[sum(Xp[a][m] * lad.K[m][b] for m in range(n)) for b in range(n)] for a in range(n)]
    Ps = frac_pow(KD, s - w)
    alpha = [lad.mu[a] * sum(Ps[a]) for a in range(n)]
    hyb = lad.stages(order)
    # block sums S[j][xi][ups][ups'] for the stage weights j = 0..N
    S = [[[[F(0)] * n for _ in range(n)] for _ in range(n)] for _ in range(N + 1)]
    for xi in range(n):
        for up2 in range(n):
            for j in range(N + 1):
                V = [F(0)] * n
                table = hyb[j]
                for x in range(n):
                    left = Xp[xi][x]
                    if left == 0:
                        continue
                    row = table[x]
                    for y2 in range(n):
                        right = Xp[up2][y2]
                        if right:
                            V[row[y2]] += left * right
                for up in range(n):
                    S[j][xi][up][up2] = sum(V[z] * Yn[z][up] for z in range(n) if V[z])

    def exterior(length):
        Pm = frac_pow(KD, length - 2 * w - 1)
        return [[[alpha[xi] * lad.mu[up] * Pm[up][up2] for up2 in range(n)] for up in range(n)] for xi in range(n)]

    triples = [(a, b, c2) for a in range(n) for b in range(n) for c2 in range(n)]
    ext_t = exterior(t)
    ext_T = exterior(T) if T else None
    out = []
    for j in range(1, N + 1):
        r = {tr: S[j][tr[0]][tr[1]][tr[2]] / S[j - 1][tr[0]][tr[1]][tr[2]] for tr in triples}

        def law(ext):
            weights = {tr: ext[tr[0]][tr[1]][tr[2]] * S[j - 1][tr[0]][tr[1]][tr[2]] for tr in triples}
            total = sum(weights.values())
            return {tr: v / total for tr, v in weights.items()}, total

        P, total = law(ext_t)
        q = sum(P[tr] * r[tr] for tr in triples)
        rmin, rmax = min(r.values()), max(r.values())
        assert rmin <= q <= rmax
        item = {"q": q, "D": -flog(q), "rmin": rmin, "rmax": rmax, "total": total,
                "sup": -flog(rmin), "inf": -flog(rmax),
                "KL": -fsum(float(P[tr]) * flog(r[tr] / q) for tr in triples),
                "chi2": float(sum(P[tr] * r[tr] * r[tr] for tr in triples) / (q * q) - 1)}
        # best good-set bound: D_j <= eps - log(1 - delta(eps)), delta = P(r < exp(-eps)) under stage j-1
        best = None
        mass_below = F(0)
        for value in sorted(set(r.values())):
            keep = 1 - mass_below                      # good set {r >= value}
            bound = -flog(value) - flog(keep)
            best = bound if best is None else min(best, bound)
            mass_below += sum(P[tr] for tr in triples if r[tr] == value)
        item["good"] = best
        if T:
            PT, _ = law(ext_T)
            qT = sum(PT[tr] * r[tr] for tr in triples)
            tau = sum(abs(P[tr] - PT[tr]) for tr in triples) / 2
            registered = 1 - (rmax / rmin - 1) * tau
            sharper = 1 - (rmax - rmin) * tau / qT
            # the same bound with tau replaced by the total variation between the laws of the scalar r_j
            law_t, law_T = defaultdict(F), defaultdict(F)
            for tr in triples:
                law_t[r[tr]] += P[tr]
                law_T[r[tr]] += PT[tr]
            tau_push = sum(abs(law_t[value] - law_T[value]) for value in law_t) / 2
            push = 1 - (rmax - rmin) * tau_push / qT
            assert q / qT >= push >= sharper >= registered  # the two-factor inequalities, exactly
            item.update({"qT": qT, "DT": -flog(qT), "tau": tau, "tau_push": tau_push,
                         "two_registered": -flog(registered) if registered > 0 else float("inf"),
                         "two_sharper": -flog(sharper) if sharper > 0 else float("inf"),
                         "two_push": -flog(push) if push > 0 else float("inf")})
        out.append(item)
    return out


# ----------------------------------------------------------------------------- homogeneous ring (method S)
class Ring:
    """Column transfer on a homogeneous ring; contiguous stages R_j = {0..j-1}. Integer matrices, one scale."""

    def __init__(self, site, c, d, s, t):
        cols = Columns(Ladder([site] * 3, c=c, d=d), s, t)
        raw = {(a, b): cols.transfer(0, a, b) for a in (0, 1) for b in (0, 1)}
        common = 1
        for matrix in raw.values():
            for row in matrix:
                for entry in row:
                    common = lcm(common, entry.denominator)
        self.T = {key: [[int(entry * common) for entry in row] for row in matrix] for key, matrix in raw.items()}
        self.nc = cols.nc
        self._powers = {0: [identity(self.nc)], 1: [identity(self.nc)]}

    def power(self, label, n):
        cache = self._powers[label]
        while len(cache) <= n:
            cache.append(mm(cache[-1], self.T[(label, label)]))
        return cache[n]

    def chain(self, labels, start, count):
        """Product of the bond transfers leaving columns start, start+1, ..., start+count-1 (mod N)."""
        N = len(labels)
        acc = identity(self.nc)
        for m in range(start, start + count):
            acc = mm(acc, self.T[(labels[m % N], labels[(m + 1) % N])])
        return acc

    def weights(self, N):
        """Integer stage sums W_0..W_N (common scale)."""
        A, B, C, D = self.T[(1, 1)], self.T[(1, 0)], self.T[(0, 0)], self.T[(0, 1)]
        values = [trace(self.power(0, N))]
        for j in range(1, N):
            X = mm(self.power(1, j - 1), B)
            Y = mm(self.power(0, N - j - 1), D)
            values.append(sum(sum(map(mul, row, column)) for row, column in zip(X, zip(*Y))))
        values.append(trace(self.power(1, N)))
        return values

    def stage_dist(self, N, j):
        """Law of rho_j under the stage measure j-1, by a three-column insertion."""
        labels = [1] * (j - 1) + [0] * (N - j + 1)
        i = j - 1
        p, nx = (i - 1) % N, (i + 1) % N
        env = self.chain(labels, nx, N - 2)
        Lp, Ln = labels[p], labels[nx]
        old_in, old_out = self.T[(Lp, 0)], self.T[(0, Ln)]
        new_in, new_out = self.T[(Lp, 1)], self.T[(1, Ln)]
        dist = defaultdict(int)
        for u in range(self.nc):
            for v in range(self.nc):
                a_old, a_new = old_in[u][v], new_in[u][v]
                for x in range(self.nc):
                    e = env[x][u]
                    old = a_old * old_out[v][x]
                    dist[(a_new * new_out[v][x], old)] += old * e
        return dist

    def block(self, N, j, ell):
        """Spatial block: columns within ell of the replaced one. Returns r on the boundary pair and its law."""
        labels_old = [1] * (j - 1) + [0] * (N - j + 1)
        labels_new = [1] * j + [0] * (N - j)
        i = j - 1
        p, nx = i - ell - 1, i + ell + 1
        assert N >= 2 * ell + 3
        M_old = self.chain(labels_old, p % N, 2 * ell + 2)
        M_new = self.chain(labels_new, p % N, 2 * ell + 2)
        env = self.chain(labels_old, nx % N, N - 2 * ell - 2)
        pairs = [(u, v) for u in range(self.nc) for v in range(self.nc)]
        weights = {(u, v): M_old[u][v] * env[v][u] for u, v in pairs}
        total = sum(weights.values())
        r = {(u, v): F(M_new[u][v], M_old[u][v]) for u, v in pairs}
        q = F(sum(M_new[u][v] * env[v][u] for u, v in pairs), total)
        rmin, rmax = min(r.values()), max(r.values())
        assert rmin <= q <= rmax
        kl = -fsum(weights[pr] / total * flog(r[pr] / q) for pr in pairs)
        chi2 = float(F(sum(weights[pr] * r[pr] * r[pr] for pr in pairs), total) / (q * q) - 1)
        best, below = None, 0
        by_value = defaultdict(int)
        for pr in pairs:
            by_value[r[pr]] += weights[pr]
        for value in sorted(by_value):
            bound = -flog(value) - flog(F(total - below, total))
            best = bound if best is None else min(best, bound)
            below += by_value[value]
        return {"q": q, "D": -flog(q), "sup": -flog(rmin), "inf": -flog(rmax), "KL": kl, "chi2": chi2, "good": best}
