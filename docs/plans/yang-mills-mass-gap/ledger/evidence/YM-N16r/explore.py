"""Exploratory blocking, mixing and fit diagnostics on the validated chains."""
from itertools import groupby, islice
from math import sqrt
from operator import mul
from pathlib import Path
from statistics import fmean, variance
import sys

SIZES = (8, 12, 16)
BETAS = range(600, 1201, 25)  # integer millibeta
BASE = 500


def jk(replicates):
    n = len(replicates)
    mean = fmean(replicates)
    return sqrt((n - 1) / n * sum((r - mean) ** 2 for r in replicates))


def tau_ips(series):
    """Initial positive paired autocovariance sum, centered on the sample mean."""
    mean = fmean(series)
    x = [v - mean for v in series]
    g0 = sum(v*v for v in x)
    n = len(x)

    def rho(k):
        # Each autocovariance uses the same 1/N factor, canceled by normalization.
        return sum(map(mul, x, islice(x, k, n))) / g0

    tau = -0.5
    for k in range(0, n // 4, 2):
        pair = rho(k) + rho(k + 1)
        if pair <= 0:
            return tau, k - 1
        tau += pair
    raise ValueError("no positive-sequence cutoff before N/4")


def stats(block, l):
    abs_m, m2, m4, spatial, temporal, signed = block
    return abs_m, 1 - m4 / (3 * m2*m2), l**3 * (m2 - abs_m**2), spatial, temporal, signed


def average(blocks):
    return tuple(map(fmean, zip(*blocks)))


def half_drift(blocks, l):
    halves = blocks[:10], blocks[10:]
    obs = [stats(average(h), l) for h in halves]
    errors = []
    for half in halves:
        reps = [stats(average(half[:j] + half[j+1:]), l) for j in range(10)]
        errors.append(list(map(jk, zip(*reps))))
    return [(y - x, (y - x) / sqrt(ex*ex + ey*ey))
            for x, y, ex, ey in zip(*obs, *errors)]


def read(raw):
    blocks, drift, acceptance, locked = {}, {}, [], []
    extrema = [[1., -1.] for _ in range(3)]
    print("# autocorrelation L beta observable tau_int last_included_lag block_over_tau")
    print("# sector L beta fraction_positive sign_changes longest_same_sign_run")
    for l in SIZES:
        for b in BETAS:
            with (raw / f"L{l:02d}_b{b:04d}.txt").open() as stream:
                eps = float(next(stream).split()[8])
                m, sp, tp = [], [], []
                for _ in range(20000):
                    v, s, t = map(float, next(stream).split())
                    m.append(v)
                    sp.append(s)
                    tp.append(t)
                acc = float(next(stream).split()[2])
            for bounds, series in zip(extrema, (m, sp, tp)):
                bounds[0] = min(bounds[0], min(series))
                bounds[1] = max(bounds[1], max(series))
            acceptance.append((acc, l, b, eps))
            signs = [v > 0 for v in m]
            runs = [sum(1 for _ in group) for _, group in groupby(signs)]
            if len(runs) == 1:
                locked.append((l, b))
            mb = []
            for i in range(0, len(m), BASE):
                batch = m[i:i+BASE]
                m2 = [v*v for v in batch]
                mb.append((fmean(map(abs, batch)), fmean(m2), fmean(v*v for v in m2),
                           fmean(sp[i:i+BASE]), fmean(tp[i:i+BASE]), fmean(batch)))
            blocks[l, b] = mb
            drift[l, b] = half_drift([average(mb[j:j+2]) for j in range(0, len(mb), 2)], l)
            if l == 16 and b in (825, 850, 875, 900):
                _, u2, u4, *_ = average(mb)
                # Delta-method influence of M^2 and M^4 on U4, up to scale and shift.
                influence = [(2 * u4 / u2) * v*v - v**4 for v in m]
                print("sector", l, f"{b/1000:.3f}", f"{fmean(signs):.5f}", len(runs)-1, max(runs))
                for label, series in (("M", m), ("absM", list(map(abs, m))), ("U4_influence", influence)):
                    tau, lag = tau_ips(series)
                    print("autocorrelation", l, f"{b/1000:.3f}", label, f"{tau:.3f}", lag, f"{1000/tau:.3f}")
    print("# acceptance extreme L beta acceptance epsilon")
    for label, row in [("min", min(acceptance)), ("max", max(acceptance))]:
        value, l, b, eps = row
        print("acceptance", label, l, f"{b/1000:.3f}", f"{value:.6f}", f"{eps:.6f}")
    cap = [a for a in acceptance if a[3] == 3.141593]
    away = [a for a in acceptance if abs(a[0]-0.5) > 0.05]
    print("eps_at_pi", len(cap), "acceptance_outside_0.45_to_0.55", len(away),
          "of_these_at_pi", sum(a in cap for a in away))
    for l in SIZES:
        print("single_sign_betas", l, *[f"{b/1000:.3f}" for size, b in locked if size == l])
    for obs, (lo, hi) in zip(("M", "spatial", "temporal"), extrema):
        print("observed_range", obs, f"{lo:.12f}", f"{hi:.12f}")
    print("# drift observable L beta mean_second_minus_first z_abs_ranked count_abs_z_gt_3")
    for j, observable in enumerate(("absM", "U4", "chi", "spatial", "temporal", "M")):
        pairs = sorted(((v[j], l, b) for (l, b), v in drift.items()),
                       key=lambda row: -abs(row[0][1]))
        hits = sum(abs(z) > 3 for (_, z), _, _ in pairs)
        for (diff, z), l, b in pairs[:max(1, hits)]:
            print("drift", observable, l, f"{b/1000:.3f}", f"{diff:.9f}", f"{z:.3f}", hits)
    return blocks


def curves(blocks, width):
    # Each beta is independently simulated. Delete the same time block at every beta and size.
    stride = width // BASE
    n = 20000 // width
    grids = [{} for _ in range(n + 1)]  # full sample first
    for (l, b), raw in blocks.items():
        batches = [average(raw[i:i+stride]) for i in range(0, len(raw), stride)]
        for j, grid in enumerate(grids):
            sample = batches if j == 0 else batches[:j-1] + batches[j:]
            ab, m2, m4, *_ = average(sample)
            grid[l, b] = 1 - m4 / (3*m2*m2), l**3 * (m2 - ab*ab)
    return grids


def crossing(grid, small, large):
    peak = max(BETAS, key=lambda k: grid[large, k][1])
    d = {b: grid[large, b][0] - grid[small, b][0] for b in BETAS}
    roots = [b - 25*d[b]/(d[b+25] - d[b]) for b in BETAS[:-1] if d[b] < 0 < d[b+25]]
    return min(roots, key=lambda r: abs(r - peak)) / 1000, roots


def linear_fit(grid, small, large, points):
    xbar = fmean(points)
    y = [grid[large, b][0] - grid[small, b][0] for b in points]
    slope = sum((x-xbar) * yi for x, yi in zip(points, y)) / sum((x-xbar)**2 for x in points)
    return (xbar - fmean(y) / slope) / 1000


def check_plaquette_errors(blocks, registered):
    # For a linear mean the delete-block error equals the sample SD of block means / sqrt(n).
    count = 0
    largest_difference = 0.
    for line in registered.read_text().splitlines():
        w = line.split()
        if w[0] != "chain":
            continue
        base = blocks[int(w[1]), round(float(w[2]) * 1000)]
        for column, printed in [(3, float(w[11])), (4, float(w[13]))]:
            means = [fmean((a[column], b[column])) for a, b in zip(base[::2], base[1::2])]
            diff = abs(sqrt(variance(means) / len(means)) - printed)
            largest_difference = max(largest_difference, diff)
            count += 1
    if count != 150 or largest_difference > 0.501e-12:
        raise ValueError("blind plaquette error cross-check failed")
    print("plaquette_error_crosscheck", count, "max_absolute_difference", f"{largest_difference:.3e}")


def explore(raw, registered):
    blocks = read(raw)
    check_plaquette_errors(blocks, registered)
    print("# blocking width L1 L2 full_crossing se replicate_min replicate_max")
    for width in (500, 1000, 2000, 4000):
        grids = curves(blocks, width)
        for b in (850, 875):
            se = jk([g[16, b][0] for g in grids[1:]])
            print("binder_error", width, 16, f"{b/1000:.3f}", f"{se:.9f}")
        for l1, l2 in zip(SIZES[:-1], SIZES[1:]):
            roots = [crossing(g, l1, l2) for g in grids]
            central = roots[0][0]
            reps = [r for r, _ in roots[1:]]
            print("blocking", width, l1, l2, f"{central:.9f}", f"{jk(reps):.9f}",
                  f"{min(reps):.9f}", f"{max(reps):.9f}")
            if width != 1000:
                continue
            changes = sum(min(candidates, key=lambda r: abs(r - 1000*central))/1000 != selected
                          for selected, candidates in roots[1:])
            print("pi_vs_registered_root_selection_differences", l1, l2, changes)
            for pts in [(850, 875, 900), (825, 850, 875, 900)]:
                fits = [linear_fit(g, l1, l2, pts) for g in grids]
                print("linear_fit", l1, l2, f"{min(pts)/1000:.3f}", f"{max(pts)/1000:.3f}",
                      len(pts), f"{fits[0]:.9f}", f"{jk(fits[1:]):.9f}")


if __name__ == "__main__":
    explore(Path(sys.argv[1]), Path(sys.argv[2]))
