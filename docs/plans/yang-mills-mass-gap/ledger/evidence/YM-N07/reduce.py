#!/usr/bin/env python3
"""YM-N07 reduction: reads the `dispersion_fit` outputs and evaluates the pre-registered predictions.

Usage: python3 -B reduce.py <fits directory> [<fits directory> ...]

Standard library only. Every number printed here is a statistic of sampled correlators at sampled couplings
(YM-O07): an effective mass on a lattice with periodic time is not a certified bound on an energy.
"""
import json
import math
import re
import sys
from pathlib import Path

S_STAR = 0.0062895
SEED = 1 / 80
E1_MAX_ERROR = 0.1
T_EXTENT = 16
# a*sqrt(sigma): the comparison scale of YM-N06 `analyze.py` (Teper hep-th/9812187 Table 10 inputs).
ASIG = {2.2: 0.4690, 2.3: 0.3690, 2.4: 0.2660, 2.5: 0.1881}

ROW = re.compile(r"^([GP])\s+(\d+)\s+\(([\d,]+)\)\s+(\d+)\s+(-?[\d.]+)\s+(.*)$")
VAL = re.compile(r"(-?\d+\.\d+)\(\s*(\d+)\)|(?<!\S)-(?!\S)")
SUM = re.compile(r"^(.*?)\s+s = ([\d.]+)\(([\d.]+)\)\s+F\(s\) = ([\d.]+)\(([\d.]+)\)\s+F at s - 2 err = (-?[\d.]+)")


def F(s):
    return math.log((1 + s) ** 2 / (1 + s * s))


def a_sigma(beta):
    """Returns (value, flag); flag '*' marks logarithmic interpolation, '**' extrapolation."""
    if beta in ASIG:
        return ASIG[beta], ""
    keys = sorted(ASIG)
    if beta < keys[0]:
        lo, hi, flag = keys[0], keys[1], "**"
    elif beta > keys[-1]:
        lo, hi, flag = keys[-2], keys[-1], "**"
    else:
        lo, hi, flag = max(k for k in keys if k < beta), min(k for k in keys if k > beta), "*"
    return math.exp(math.log(ASIG[lo]) + (beta - lo) / (hi - lo) * (math.log(ASIG[hi]) - math.log(ASIG[lo]))), flag


def parse(path):
    text = path.read_text().splitlines()
    head = next(line for line in text if line.startswith("L="))
    meta = dict(item.split("=") for item in head.replace("jackknife bins", "jackknife_bins").split())
    out = dict(file=path.name, L=int(meta["L"]), n=int(meta["n"]), measurements=int(meta["measurements"]),
               replicas=int(meta["replicas"]), beta=float(re.search(r"x16-([\d.]+?)\.fit", path.name).group(1)),
               G=[], P=[], sums={})
    for line in text:
        m = ROW.match(line)
        if m:
            vals = []
            for v in VAL.finditer(m.group(6)):
                vals.append(None if v.group(1) is None else (float(v.group(1)), int(v.group(2)) * 1e-4))
            while len(vals) < 3:
                vals.append(None)
            out[m.group(1)].append(dict(cls=int(m.group(2)), k=tuple(int(x) for x in m.group(3).split(",")),
                                        mult=int(m.group(4)), free=float(m.group(5)), E0=vals[0], E1=vals[1], E2=vals[2]))
            continue
        m = SUM.match(line)
        if m:
            out["sums"][re.sub(r"\s*\(\d+ classes on E_0\)", "", m.group(1)).strip()] = dict(
                s=float(m.group(2)), err=float(m.group(3)), F=float(m.group(4)), F_err=float(m.group(5)),
                F_low=float(m.group(6)), fallback=int((re.search(r"\((\d+) classes on E_0\)", m.group(1)) or [0, 0])[1]))
    return out


def pick(row, order):
    """First usable energy in `order`; E_0 is always usable, E_1 and E_2 need an error of at most E1_MAX_ERROR."""
    for name in order:
        v = row[name]
        if v is not None and (name == "E0" or v[1] <= E1_MAX_ERROR):
            return v[0], name
    return row["E0"][0], "E0"


def band(fit, order):
    n = fit["n"]
    g = sum(r["mult"] * math.exp(-n * pick(r, order)[0]) for r in fit["G"])
    p = 3 * sum(r["mult"] * math.exp(-n * pick(r, order)[0]) for r in fit["P"])
    return g, p


def crossing(points):
    """Log-linear interpolation of s in beta between the two couplings that bracket S_STAR."""
    points = sorted(points)
    for (b0, s0), (b1, s1) in zip(points, points[1:]):
        if (s0 - S_STAR) * (s1 - S_STAR) <= 0:
            return b0 + (b1 - b0) * math.log(S_STAR / s0) / math.log(s1 / s0)
    return None


fits = sorted((parse(p) for d in sys.argv[1:] for p in sorted(Path(d).glob("d-*x16-*.fit.txt"))),
              key=lambda f: (f["n"], f["beta"]))
report = []
print(f"seed line: s* = {S_STAR}, F(s*) = 1/80 = {SEED}")
print("\nTable 1. Sums printed by dispersion_fit (jackknife errors) and the recomputation from the class tables.")
print("n  L  beta  meas   | four states | free model  | G band E_1 | G+P bands E_1 (primary) | F at s-2err | side | G/free | on E_0 | recomputed")
for f in fits:
    S = f["sums"]
    four, free = S["four states, E_1"], S["free dispersion on E_1 of class 0"]
    gb, prim = S["G band measured, E_1"], S["G and P bands measured, E_1"]
    g, p = band(f, ("E1", "E0"))
    side = "above" if prim["F_low"] > SEED else "below"
    row = dict(n=f["n"], L=f["L"], beta=f["beta"], measurements=f["measurements"], four=four["s"], free=free["s"],
               free_err=free["err"], g_band=gb["s"], g_band_err=gb["err"], primary=prim["s"], primary_err=prim["err"],
               primary_F=prim["F"], primary_F_low=prim["F_low"], side=side, g_over_free=gb["s"] / free["s"],
               fallback=prim["fallback"], recomputed=g + p,
               secondary=S["G and P bands measured, E_0"]["s"], secondary_F_low=S["G and P bands measured, E_0"]["F_low"])
    report.append(row)
    print(f"{f['n']}  {f['L']:2d} {f['beta']:.3f} {f['measurements']:7d} | {four['s']:.6f}    | {free['s']:.5f}({free['err']:.5f}) | "
          f"{gb['s']:.6f}({gb['err']:.6f}) | {prim['s']:.6f}({prim['err']:.6f}) | {prim['F_low']:.5f} | {side} | "
          f"{gb['s'] / free['s']:.3f} | {prim['fallback']:3d} | {g + p:.6f}")

print("\nTable 2. Lowest momentum classes: E_1 against the free lattice relation cosh E = cosh m + sum(1 - cos p)")
print("and against sqrt(m^2 + p^2), m = E_1 at zero momentum. Deviations in percent.")
disp = []
for f in fits:
    m = f["G"][0]["E1"][0]
    for k in ((0, 0, 1), (0, 1, 1), (1, 1, 1), (0, 0, 2)):
        r = next(r for r in f["G"] if r["k"] == k)
        p2 = sum((2 * math.pi * x / f["L"]) ** 2 for x in k)
        cont = math.sqrt(m * m + p2)
        e1, err = r["E1"]
        e2 = r["E2"]
        d = dict(n=f["n"], beta=f["beta"], k=k, E1=e1, err=err, free=r["free"], cont=cont,
                 dev_free=100 * (e1 / r["free"] - 1), dev_cont=100 * (e1 / cont - 1), E2=e2[0] if e2 else None)
        disp.append(d)
        print(f"n={f['n']} beta={f['beta']:.3f} k={k}: E_1 = {e1:.4f}({err:.4f})  free {r['free']:.4f} ({d['dev_free']:+.1f}%)  "
              f"continuum {cont:.4f} ({d['dev_cont']:+.1f}%)" + (f"  E_2 = {e2[0]:.4f}({e2[1]:.4f})" if e2 else ""))

print("\nTable 3. Sensitivity, not pre-registered: the same sum with E_2 where its error is at most 0.1 (then E_1, then E_0).")
print("Central values only. Classes with E_1 (T - 4) < 5 are counted (periodic image above e^-5).")
for f, row in zip(fits, report):
    g, p = band(f, ("E2", "E1", "E0"))
    used = sum(1 for r in f["G"] + f["P"] if pick(r, ("E2", "E1", "E0"))[1] == "E2")
    light = sum(1 for r in f["G"] + f["P"] if r["E1"] is not None and r["E1"][0] * (T_EXTENT - 4) < 5)
    row.update(e2_variant=g + p, e2_classes=used, light_classes=light)
    print(f"n={f['n']} beta={f['beta']:.3f}: s = {g + p:.6f} ({(g + p) / row['primary']:.2f} x primary), {used} classes on E_2, "
          f"{light} classes with E_1 (T-4) < 5, side {'above' if g + p > S_STAR else 'below'}")

print("\nTable 4. Crossing of s* by log-linear interpolation in beta, per n, and the short side in units of 1/sqrt(sigma).")
print("Scale (a): YM-N06 comparison table (* interpolated, ** extrapolated). Scale (b): Nambu-Goto with the measured")
print("zero-momentum torelon E_1 at each coupling, sigma = (E_T + pi/(3L))/L, log-interpolated to the crossing.")
cross = []
for n in sorted({f["n"] for f in fits}):
    sel = [(f, row) for f, row in zip(fits, report) if f["n"] == n]
    for name in ("primary", "e2_variant", "free", "secondary"):
        bc = crossing([(row["beta"], row[name]) for _, row in sel])
        if bc is None:
            print(f"n={n} {name}: no crossing between the sampled couplings "
                  f"({', '.join(('above' if row[name] > S_STAR else 'below') for _, row in sel)})")
            cross.append(dict(n=n, statistic=name, beta=None))
            continue
        a, flag = a_sigma(round(bc, 6))
        pts = sorted((f["beta"], math.sqrt((f["P"][0]["E1"][0] + math.pi / (3 * f["L"])) / f["L"])) for f, _ in sel)
        (b0, a0), (b1, a1) = next((u, v) for u, v in zip(pts, pts[1:]) if u[0] <= bc <= v[0])
        ang = math.exp(math.log(a0) + (bc - b0) / (b1 - b0) * (math.log(a1) - math.log(a0)))
        cross.append(dict(n=n, statistic=name, beta=bc, x_table=n * a, table_flag=flag, x_torelon=n * ang))
        print(f"n={n} {name}: beta = {bc:.4f}, n a sqrt(sigma) = {n * a:.3f}{flag} (a), {n * ang:.3f} (b)")

print("\nTable 5. Convexity, not pre-registered: e^{-nE} is convex in E, so a noisy E inflates the term on average.")
print("For Gaussian noise of size err the factor is exp(n^2 err^2 / 2). Weighted over the classes of the primary sum:")
for f, row in zip(fits, report):
    n = f["n"]
    tot = infl = worst = 0.0
    for r, w in [(r, 1) for r in f["G"]] + [(r, 3) for r in f["P"]]:
        e, name = pick(r, ("E1", "E0"))
        term = w * r["mult"] * math.exp(-n * e)
        factor = math.exp((n * r[name][1]) ** 2 / 2)
        tot, infl, worst = tot + term, infl + term * (factor - 1), max(worst, factor)
    row.update(convexity=infl / tot)
    print(f"n={n} beta={f['beta']:.3f}: expected inflation of s {100 * infl / tot:.2f}%, largest single-class factor {worst:.3f}")

print("\nPredictions of the pre-registration (2026-11-28):")
p1 = [r for r in report if r["n"] in (4, 6)]
print("1. primary above 1/80 at n = 4 (2.00, 2.10) and n = 6 (2.25, 2.30): "
      + ", ".join(f"n={r['n']} {r['beta']:.2f} {r['primary_F_low']:.5f} {'ok' if r['primary_F_low'] > SEED else 'FAILS'}" for r in p1))
print("2. G band (E_1) between 0.5 and 2 times the free model: "
      + ", ".join(f"n={r['n']} {r['beta']:.2f} {r['g_over_free']:.3f} {'ok' if 0.5 <= r['g_over_free'] <= 2 else 'FAILS'}" for r in report))
worst = {}
for d in disp:
    if d["k"] != (0, 0, 2):
        key = (d["n"], d["beta"])
        worst[key] = max(worst.get(key, 0), abs(d["dev_free"]))
print("3. three lowest nonzero classes within 5% of the free relation: "
      + ", ".join(f"n={k[0]} {k[1]:.2f} max {v:.1f}% {'ok' if v <= 5 else 'FAILS'}" for k, v in sorted(worst.items())))
r240 = next(r for r in report if r["n"] == 8 and abs(r["beta"] - 2.40) < 1e-9)
r235 = next(r for r in report if r["n"] == 8 and abs(r["beta"] - 2.35) < 1e-9)
fg = F(r235["g_band"])
print(f"4. n = 8: primary at 2.40 = {r240['primary_F_low']:.5f} {'ok' if r240['primary_F_low'] > SEED else 'FAILS'}; "
      f"F of the G band at 2.35 = {fg:.5f}, predicted in [0.006, 0.014]: {'ok' if 0.006 <= fg <= 0.014 else 'FAILS'}")
json.dump(dict(s_star=S_STAR, table=report, dispersion=[dict(d, k=list(d["k"])) for d in disp], crossings=cross),
          open(Path(__file__).with_name("reduction.json"), "w"), indent=1)
