#!/usr/bin/env python3
"""YM-N07b at n = 12: the registered reduction (predictions 3 and 4) and the checks added after the fits existed.

Usage: python3 -B reduce_n12.py <fits directory>

The fits directory holds the subdirectories written by fits.sh. Pre-registered (section YM-N07b of
notes/YM-N07-dispersion.md and its deviation notes): laptop/ (two streams per coupling, dispersion_fit 12 20),
desktop/ (four streams, 12 10), combined/ (six streams, 12 4). Checks chosen after the fits existed: combined-7/,
desktop-5/, half1/, half2/, skip20/, stream/. The comparison across n reads the YM-N07 fits (../fits-mac) and
crossings (../reduction.json).

Written 2026-11-30 after the n = 12 fits existed. Standard library only. Every number is a statistic of sampled
correlators at sampled couplings (YM-O07), never a bound.
"""
import json
import math
import re
import sys
from pathlib import Path

S_STAR = 0.0062895
E1_MAX_ERROR = 0.1
N, L = 12, 24
BETAS = (2.47, 2.52)
# Scale (a), pre-registered: the comparison table of YM-N06 analyze.py, logarithmic interpolation; outside
# [2.2, 2.5] it extrapolates from the nearest pair.
ASIG_A = {2.2: 0.4690, 2.3: 0.3690, 2.4: 0.2660, 2.5: 0.1881}
# Teper scale: the same table with Teper hep-th/9812187 Table 10 at 2.6 and 2.7 added (the values used for the
# n = 16 analysis). Quoted errors at 2.5, 2.6, 2.7: 0.0028, 0.0030, 0.0020; none recorded here for 2.2 to 2.4.
TEPER = {2.2: 0.4690, 2.3: 0.3690, 2.4: 0.2660, 2.5: 0.1881, 2.6: 0.1326, 2.7: 0.1005}
TEPER_REL_ERR = {2.5: 0.0028 / 0.1881, 2.6: 0.0030 / 0.1326, 2.7: 0.0020 / 0.1005}
# SU(2): T_c / sqrt(sigma) = 0.596(4) + 0.453(30)/N^2 at N = 2 (Lucini, Teper, Wenger, hep-lat/0307017)
TC_OVER_SQRT_SIGMA = 0.596 + 0.453 / 4
HBARC_OVER_SQRT_SIGMA_FM = 0.1973 / 0.44  # 1/sqrt(sigma) in fm for the conventional sqrt(sigma) = 440 MeV

ROW = re.compile(r"^([GP])\s+(\d+)\s+\(([\d,]+)\)\s+(\d+)\s+(-?[\d.]+)\s+(.*)$")
VAL = re.compile(r"(-?\d+\.\d+)\(\s*(\d+)\)|(?<!\S)-(?!\S)")
SUM = re.compile(r"^(.*?)\s+s = ([\d.]+)\(([\d.]+)\)\s+F\(s\) = ([\d.]+)\(([\d.]+)\)\s+F at s - 2 err = (-?[\d.]+)")
fits_dir = Path(sys.argv[1])
here = Path(__file__).resolve().parent
out = {}


def F(s):
    return math.log((1 + s) ** 2 / (1 + s * s))


def interp(table, beta):
    """Logarithmic interpolation in beta between the bracketing entries; extrapolation from the nearest pair."""
    keys = sorted(table)
    if beta in table:
        return table[beta], ""
    if beta < keys[0]:
        lo, hi, flag = keys[0], keys[1], "**"
    elif beta > keys[-1]:
        lo, hi, flag = keys[-2], keys[-1], "**"
    else:
        lo, hi, flag = max(k for k in keys if k < beta), min(k for k in keys if k > beta), "*"
    return math.exp(math.log(table[lo]) + (beta - lo) / (hi - lo) * (math.log(table[hi]) - math.log(table[lo]))), flag


def scale_a(beta):
    return interp(ASIG_A, beta)


def scale_t(beta):
    return interp(TEPER, beta)


def teper_rel_err(beta):
    """Relative error of the Teper scale: interpolated between the quoted errors; 1.5% (the value at 2.5) below 2.5."""
    if beta <= 2.5:
        return TEPER_REL_ERR[2.5]
    lo = 2.5 if beta <= 2.6 else 2.6
    f = (beta - lo) / 0.1
    return (1 - f) * TEPER_REL_ERR[lo] + f * TEPER_REL_ERR[round(lo + 0.1, 1)]


def parse(path):
    text = path.read_text().splitlines()
    head = next(line for line in text if line.startswith("L="))
    meta = dict(item.split("=") for item in head.replace("jackknife bins", "jackknife_bins").split())
    seed = re.search(r"-s(\d+)\.fit", path.name)
    fit = dict(file=path.name, L=int(meta["L"]), n=int(float(meta["n"])), measurements=int(meta["measurements"]),
               replicas=int(meta["replicas"]), jackknife=int(meta["jackknife_bins"]),
               beta=float(re.search(r"x16-(\d\.\d+)", path.name).group(1)), seed=seed.group(1) if seed else None,
               G=[], P=[], sums={})
    for line in text:
        m = ROW.match(line)
        if m:
            vals = [None if v.group(1) is None else (float(v.group(1)), int(v.group(2)) * 1e-4) for v in VAL.finditer(m.group(6))]
            vals += [None] * (3 - len(vals))
            fit[m.group(1)].append(dict(cls=int(m.group(2)), k=tuple(int(x) for x in m.group(3).split(",")),
                                        mult=int(m.group(4)), free=float(m.group(5)), E0=vals[0], E1=vals[1], E2=vals[2]))
            continue
        m = SUM.match(line)
        if m:
            fb = re.search(r"\((\d+) classes on E_0\)", m.group(1))
            fit["sums"][re.sub(r"\s*\(\d+ classes on E_0\)", "", m.group(1)).strip()] = dict(
                s=float(m.group(2)), err=float(m.group(3)), F_low=float(m.group(6)), fallback=int(fb[1]) if fb else 0)
    return fit


def usable(row, name):
    v = row[name]
    return v is not None and (name == "E0" or v[1] <= E1_MAX_ERROR)


def energy(row, order, fill):
    for name in order:
        if usable(row, name):
            return row[name][0], name
    return (row["free"], "free") if fill else (row["E0"][0], "E0")


def band(fit, order=("E1",), fill=False, factor=1.0):
    """3 sum_q exp(-n E_T(q)) + sum_k exp(-n E_G(k)) with the energy rule `order`, then E_0 (or the free-dispersion
    energy of the class when fill is set); every energy multiplied by `factor`."""
    n = fit["n"]
    g = sum(r["mult"] * math.exp(-n * factor * energy(r, order, fill)[0]) for r in fit["G"])
    p = 3 * sum(r["mult"] * math.exp(-n * factor * energy(r, order, fill)[0]) for r in fit["P"])
    return g + p


def crossing(points):
    """Log-linear crossing of S_STAR in beta from two points (b0, s0, e0), (b1, s1, e1): (beta, error, kind)."""
    (b0, s0, e0), (b1, s1, e1) = sorted(points)
    u0, u1, us = math.log(s0), math.log(s1), math.log(S_STAR)
    bc = b0 + (b1 - b0) * (us - u0) / (u1 - u0)
    d0 = (b1 - b0) * (us - u1) / (u1 - u0) ** 2
    d1 = -(b1 - b0) * (us - u0) / (u1 - u0) ** 2
    err = math.hypot(d0 * e0 / s0, d1 * e1 / s1)
    kind = "interpolated" if (s0 - S_STAR) * (s1 - S_STAR) <= 0 else "EXTRAPOLATED"
    return bc, err, kind


def crossing_in_x(points):
    """The same crossing with log s linear in log x, x = n a sqrt(sigma) on the Teper scale."""
    (b0, s0, _), (b1, s1, _) = sorted(points)
    v0, v1 = math.log(N * scale_t(b0)[0]), math.log(N * scale_t(b1)[0])
    return math.exp(v0 + (v1 - v0) * (math.log(S_STAR) - math.log(s0)) / (math.log(s1) - math.log(s0)))


def load(sub):
    d = fits_dir / sub
    return {f["beta"]: f for f in (parse(p) for p in sorted(d.glob("d-24x16-*.fit.txt")))} if sub != "stream" else \
        [parse(p) for p in sorted(d.glob("d-24x16-*.fit.txt"))]


SETS = ("laptop", "desktop", "combined", "combined-7", "desktop-5", "half1", "half2", "skip20")
fits = {s: load(s) for s in SETS}
streams = load("stream")
prim = "G and P bands measured, E_1"

print(f"YM-N07b, n = {N}, lattice {L}^3 x 16. Seed line s* = {S_STAR}, F(s*) = 1/80.")
print("Primary statistic (pre-registered): glueball and torelon bands with E_1, falling back to E_0 by the fixed rule.\n")

print("Table 1. Sums printed by dispersion_fit, per fit set (jackknife errors). First three sets pre-registered.")
print("set         beta  repl jk  measurements | four states | free model     | G band E_1      | primary (G+P, E_1) "
      "| F at s-2err | G/free | classes on E_0 | recomputed")
table1 = []
for s in SETS:
    for b in BETAS:
        f = fits[s][b]
        S = f["sums"]
        p = S[prim]
        rec = band(f, ("E1",))
        g_over_free = S["G band measured, E_1"]["s"] / S["free dispersion on E_1 of class 0"]["s"]
        table1.append(dict(set=s, beta=b, replicas=f["replicas"], jackknife=f["jackknife"], measurements=f["measurements"],
                           four=S["four states, E_1"]["s"], free=S["free dispersion on E_1 of class 0"]["s"],
                           g_band=S["G band measured, E_1"]["s"], primary=p["s"], primary_err=p["err"],
                           F_low=p["F_low"], g_over_free=g_over_free, fallback=p["fallback"], recomputed=rec))
        print(f"{s:11s} {b:.2f} {f['replicas']:4d} {f['jackknife']:3d} {f['measurements']:9d}    | "
              f"{S['four states, E_1']['s']:.6f}    | {S['free dispersion on E_1 of class 0']['s']:.6f}({S['free dispersion on E_1 of class 0']['err']:.6f}) | "
              f"{S['G band measured, E_1']['s']:.6f}({S['G band measured, E_1']['err']:.6f}) | {p['s']:.6f}({p['err']:.6f}) "
              f"| {p['F_low']:.5f}     | {g_over_free:.3f}  | {p['fallback']:3d} of {len(f['G']) + len(f['P'])}     | {rec:.6f}")
out["table1"] = table1

print("\nPrediction 3 (pre-registered): s(2.47) < s* < s(2.52) in the combined fit; the machines agree within three")
print("combined errors at each coupling; the interpolated crossing lies at n a sqrt(sigma) in [2.1, 2.5] on scale (a).")
print("Falsifier: both couplings on the same side of s*.")
c = fits["combined"]
sides = {}
for b in BETAS:
    p = c[b]["sums"][prim]
    sides[b] = "below" if p["s"] < S_STAR else "above"
    print(f"  combined, beta {b}: s = {p['s']:.6f}({p['err']:.6f}), {sides[b]} s*; (s* - s)/err = {(S_STAR - p['s']) / p['err']:.0f}; "
          f"F at s - 2 err = {p['F_low']:.5f} against 1/80 = 0.0125")
agree = {}
for b in BETAS:
    pl, pd = fits["laptop"][b]["sums"][prim], fits["desktop"][b]["sums"][prim]
    z = abs(pl["s"] - pd["s"]) / math.hypot(pl["err"], pd["err"])
    agree[b] = z
    print(f"  machines, beta {b}: laptop {pl['s']:.6f}({pl['err']:.6f}), desktop {pd['s']:.6f}({pd['err']:.6f}), "
          f"difference {z:.2f} combined errors: {'ok' if z <= 3 else 'FAILS'}")
same_side = sides[2.47] == sides[2.52]
x52a, fl = scale_a(2.52)
print(f"  crossing: {'none between the sampled couplings; ' if same_side else ''}"
      f"x(2.47) = {N * scale_a(2.47)[0]:.3f}, x(2.52) = {N * x52a:.3f}{fl} on scale (a)")
verdict3 = "FAILS: the falsifier is triggered (both couplings below s*)" if same_side else "see crossing"
print(f"  Prediction 3: {verdict3}.")
out["prediction3"] = dict(sides=sides, machine_z=agree, falsifier=same_side)

print("\nPrediction 4 (pre-registered): for the three lowest nonzero momentum classes, E_1 within 3% of")
print("sqrt(E_1(0)^2 + p^2), p = 2 pi k / 24. Deviation (E_1 / that - 1), error from E_1 of the class alone.")
p4 = []
for s in ("combined", "laptop", "desktop"):
    for b in BETAS:
        f = fits[s][b]
        m = f["G"][0]["E1"][0]
        cells = []
        for k in ((0, 0, 1), (0, 1, 1), (1, 1, 1), (0, 0, 2)):
            r = next(r for r in f["G"] if r["k"] == k)
            cont = math.sqrt(m * m + sum((2 * math.pi * x / L) ** 2 for x in k))
            dev, err = 100 * (r["E1"][0] / cont - 1), 100 * r["E1"][1] / cont
            if s == "combined":
                p4.append(dict(beta=b, k=list(k), E1=r["E1"][0], err=r["E1"][1], cont=cont, dev=dev, dev_err=err,
                               counted=k != (0, 0, 2)))
            cells.append(f"{k}: {dev:+.1f}({err:.1f})%")
        print(f"  {s:8s} beta {b}: m = {m:.4f}  " + "  ".join(cells))
worst = max(abs(d["dev"]) for d in p4 if d["counted"])
print(f"  Prediction 4 (combined fit, three lowest classes, both couplings): largest |deviation| {worst:.1f}%: "
      f"{'holds' if worst <= 3 else 'FAILS'}. (0,0,2) is shown for comparison and is not part of the prediction.")
out["prediction4"] = dict(rows=p4, worst=worst)

print("\nTable 2. Classes on E_0 (the fallback rule), combined fit: count by channel, the lowest momentum that falls back,")
print("and the weight of the fallback classes in s under E_0 and under the free-dispersion energy of the class.")
for b in BETAS:
    f = c[b]
    for ch, w in (("G", 1), ("P", 3)):
        fb = [r for r in f[ch] if not usable(r, "E1")]
        low = min(fb, key=lambda r: sum(x * x for x in r["k"]))
        e0 = w * sum(r["mult"] * math.exp(-N * r["E0"][0]) for r in fb)
        fr = w * sum(r["mult"] * math.exp(-N * r["free"]) for r in fb)
        print(f"  beta {b} {ch}: {len(fb)} of {len(f[ch])} classes, {sum(r['mult'] for r in fb)} of "
              f"{sum(r['mult'] for r in f[ch])} momenta; lowest {low['k']}; weight with E_0 {e0:.2e}, with the free energy {fr:.2e}")

print("\nTable 3. Sensitivity, not pre-registered (central values, combined fit). Variants of the energy rule:")
print("  E_1      the primary rule (recomputed from the class table)")
print("  E_2      E_2 where its error is at most 0.1, then E_1, then E_0 (E_1 is not a plateau)")
print("  fill     E_1; classes that fall back take the free-dispersion energy instead of E_0 (generous)")
print("  E_2+fill both")
print("  torelon  illustration only: every energy of the primary rule divided by the ratio of the measured torelon at rest")
print("           (E_1) to its Nambu-Goto value on the Teper scale at the same coupling (Table 5)")
variants = {}
for b in BETAS:
    f = c[b]
    tor = f["P"][0]["E1"][0]
    a = scale_t(b)[0]
    ng = a * a * L - math.pi / (3 * L)
    v = {"E_1": band(f, ("E1",)), "E_2": band(f, ("E2", "E1")), "fill": band(f, ("E1",), fill=True),
         "E_2+fill": band(f, ("E2", "E1"), fill=True), "torelon": band(f, ("E1",), factor=ng / tor)}
    variants[b] = v
    print(f"  beta {b}: " + "  ".join(f"{k} {x:.6f} ({'above' if x > S_STAR else 'below'})" for k, x in v.items())
          + f"   [torelon ratio {tor / ng:.4f}]")
out["variants"] = variants

print("\nTable 4. Checks of the primary value, not pre-registered: difference in combined jackknife errors.")
pairs = (("half1", "half2", "first half against second half of every stream (independent samples)"),
         ("skip20", "combined", "first 20 bins dropped against all bins (same data mostly)"),
         ("combined-7", "combined", "42 jackknife bins against the registered 24"),
         ("desktop-5", "desktop", "20 jackknife bins against the registered 40"))
for a_, b_, what in pairs:
    cells = []
    for b in BETAS:
        x, y = fits[a_][b]["sums"][prim], fits[b_][b]["sums"][prim]
        cells.append(f"beta {b}: {x['s']:.6f}({x['err']:.6f}) vs {y['s']:.6f}({y['err']:.6f}), "
                     f"{(x['s'] - y['s']) / math.hypot(x['err'], y['err']):+.2f}")
    print(f"  {a_} vs {b_} ({what}):\n     " + "\n     ".join(cells))

print("\nTable 5. Each stream alone (dispersion_fit 12 40; more classes fall back, which lowers s): primary s, and the")
print("zero-momentum E_1 of the glueball and of the torelon. chi^2 per degree of freedom about the weighted mean.")
for b in BETAS:
    rows = [f for f in streams if f["beta"] == b]
    for name, get in (("primary s", lambda f: (f["sums"][prim]["s"], f["sums"][prim]["err"])),
                      ("glueball E_1(0)", lambda f: f["G"][0]["E1"]), ("torelon E_1(0)", lambda f: f["P"][0]["E1"])):
        vals = [(f["seed"], *get(f)) for f in rows]
        w = [1 / e ** 2 for _, _, e in vals]
        mu = sum(wi * v for wi, (_, v, _) in zip(w, vals)) / sum(w)
        chi2 = sum(((v - mu) / e) ** 2 for _, v, e in vals) / (len(vals) - 1)
        print(f"  beta {b} {name:16s}: " + "  ".join(f"{sd} {v:.5f}({e:.5f})" for sd, v, e in vals)
              + f"  | chi2/dof {chi2:.2f}")

print("\nTable 6. States at rest against an independent scale, n = 4 to 12 (Teper scale; ** extrapolated).")
print("Torelon: E/(sigma L - pi/(3L)); glueball: m/sqrt(sigma); E_1 and E_2 effective masses.")
diag = []
older = [parse(p) for p in sorted((here.parent / "fits-mac").glob("d-*x16-*.fit.txt"))]
for f in sorted(older + [c[b] for b in BETAS], key=lambda f: (f["n"], f["beta"])):
    a, flag = scale_t(f["beta"])
    ng = a * a * f["L"] - math.pi / (3 * f["L"])
    t1, t2 = f["P"][0]["E1"], f["P"][0]["E2"]
    g1, g2 = f["G"][0]["E1"], f["G"][0]["E2"]
    row = dict(n=f["n"], beta=f["beta"], x=f["n"] * a, flag=flag, tor_E1=t1[0] / ng, tor_E2=t2[0] / ng if t2 else None,
               glue_E1=g1[0] / a, glue_E2=g2[0] / a if g2 else None)
    diag.append(row)
    print(f"  n={f['n']:2d} beta {f['beta']:.2f} x = {f['n'] * a:.3f}{flag:2s}: torelon E_1 {t1[0] / ng:.3f}({t1[1] / ng:.3f})"
          + (f" E_2 {t2[0] / ng:.3f}({t2[1] / ng:.3f})" if t2 else " E_2 -") +
          f" | glueball E_1 {g1[0] / a:.2f}({g1[1] / a:.2f})" + (f" E_2 {g2[0] / a:.2f}({g2[1] / a:.2f})" if g2 else " E_2 -"))
out["at_rest"] = diag

print("\nTable 7. Where the statistic crosses s*, n = 4 to 12. n = 4, 6, 8 from YM-N07 (reduction.json, primary);")
print("n = 12 from the combined fit. Statistical error on beta from the two jackknife errors; x = n a sqrt(sigma).")
old = json.loads((here.parent / "reduction.json").read_text())
seq = []
for cr in old["crossings"]:
    if cr["statistic"] == "primary":
        a, fl = scale_t(cr["beta"])
        seq.append(dict(n=cr["n"], beta=cr["beta"], x_a=cr["x_table"], x_t=cr["n"] * a, flag=fl, kind="interpolated"))
        print(f"  n={cr['n']:2d}: beta {cr['beta']:.4f} interpolated; x = {cr['x_table']:.3f} (a), {cr['n'] * a:.3f}{fl} (Teper)")
for label, v in (("primary", None), ("E_2", "E_2"), ("fill", "fill"), ("E_2+fill", "E_2+fill"), ("torelon", "torelon")):
    if v is None:
        pts = [(b, c[b]["sums"][prim]["s"], c[b]["sums"][prim]["err"]) for b in BETAS]
    else:
        pts = [(b, variants[b][v], c[b]["sums"][prim]["err"] * variants[b][v] / c[b]["sums"][prim]["s"]) for b in BETAS]
    bc, be, kind = crossing(pts)
    xa, fa = scale_a(bc)
    xt, ft = scale_t(bc)
    rel = teper_rel_err(bc)
    xlo, xhi = N * scale_t(bc + be)[0], N * scale_t(bc - be)[0]
    xlx = crossing_in_x(pts)
    entry = dict(n=12, statistic=label, beta=bc, beta_err=be, kind=kind, x_a=N * xa, x_t=N * xt, x_stat=(xlo, xhi),
                 x_scale_rel=rel, x_logx=xlx)
    seq.append(entry)
    print(f"  n=12 {label:9s}: beta {bc:.4f}({be:.4f}) {kind}; x = {N * xa:.3f}{fa} (a), {N * xt:.3f}{ft} (Teper), "
          f"statistical range {xlo:.3f} to {xhi:.3f}, Teper scale error {100 * rel:.1f}% ({N * xt * rel:.3f}); "
          f"log s linear in log x instead: {xlx:.3f}")
out["crossings"] = seq

print("\nTable 8. The physical size, for a short side x / sqrt(sigma): spatial box 2x / sqrt(sigma); temperature of the")
print(f"short direction T = sqrt(sigma)/x; T/T_c with T_c = {TC_OVER_SQRT_SIGMA:.3f} sqrt(sigma) (SU(2), hep-lat/0307017 fit);")
print("lengths in fm for the conventional sqrt(sigma) = 440 MeV.")
for x in (2.87, 2.39, 2.22, N * scale_t(2.52)[0], N * scale_t(2.47)[0], seq[-5]["x_t"]):
    print(f"  x = {x:.2f}: short side {x * HBARC_OVER_SQRT_SIGMA_FM:.2f} fm, box {2 * x * HBARC_OVER_SQRT_SIGMA_FM:.2f} fm, "
          f"T/T_c = {1 / (x * TC_OVER_SQRT_SIGMA):.2f}")

json.dump(out, open(here / "reduction-n12.json", "w"), indent=1, default=str)
