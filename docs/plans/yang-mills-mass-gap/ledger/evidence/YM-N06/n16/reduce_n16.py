#!/usr/bin/env python3
"""YM-N06 at n = 16: the pre-registered reduction of the `glueball_fit` outputs.

Usage: python3 -B reduce_n16.py <n> <L> <fits directory> [<file pattern with {b} and {k}>]

Every number is a statistic of sampled correlators (YM-O07): an effective mass on a lattice with periodic time is
not a certified bound on an energy, and "+2 err" is an offset, not a confidence bound. Standard library only.
"""
import glob
import itertools
import math
import re
import sys
from pathlib import Path

SEED = 1 / 80
n, L, fits = int(sys.argv[1]), int(sys.argv[2]), Path(sys.argv[3])
pattern = sys.argv[4] if len(sys.argv) > 4 else "t-{L}x16-{b}-{k}.fit.txt"


def F(s):
    return math.log((1 + s) ** 2 / (1 + s * s))


def num(tok):
    m = re.fullmatch(r"(-?\d+)\.(\d+)\((\d+)\)", tok)
    return (float(m[1] + "." + m[2]), int(m[3]) * 10 ** (-len(m[2]))) if m else None


def read(path):
    out = {"meas": None, "eff": {}, "fit": {}}
    for line in Path(path).read_text().splitlines():
        if line.startswith("T="):
            out["meas"] = int(re.search(r"measurements=(\d+)", line)[1])
        if line.startswith("effective mass"):
            for t, tok in re.findall(r"t=(\d+): (\S+)", line):
                out["eff"][int(t)] = num(tok)
        m = re.match(r"\s+\[(\d),(\d)\]: am = (\S+)\s+chi2/dof = (\S+)", line)
        if m:
            out["fit"][(int(m[1]), int(m[2]))] = (num(m[3]), m[4])
    return out


def band(mass, dims, relativistic):
    total = 0.0
    for k in itertools.product(range(L), repeat=dims):
        if relativistic:
            p2 = sum((2 * math.pi * min(x, L - x) / L) ** 2 for x in k)
            energy = math.sqrt(mass * mass + p2)
        else:
            energy = math.acosh(math.cosh(mass) + sum(1 - math.cos(2 * math.pi * x / L) for x in k))
        total += math.exp(-n * energy)
    return total


def crossing(points):
    """First log-linear crossing of SEED in the sampled range; points are (x, value, beta)."""
    points = sorted(points, key=lambda p: p[2])
    for (x1, v1, b1), (x2, v2, b2) in zip(points, points[1:]):
        if v1 > 0 and v2 > 0 and (v1 - SEED) * (v2 - SEED) < 0:
            f = (math.log(SEED) - math.log(v1)) / (math.log(v2) - math.log(v1))
            return x1 + f * (x2 - x1), b1 + f * (b2 - b1)
    return None


betas = sorted({re.search(r"x16-(\d\.\d+?)-", Path(f).name)[1] for f in glob.glob(str(fits / f"t-{L}x16-*"))})
rows = []
for b in betas:
    res = {}
    for kind in ("tor", "plaq"):
        found = glob.glob(str(fits / pattern.format(L=L, b=b, k=kind)))
        if len(found) != 1:
            raise SystemExit(f"expected one {kind} fit at beta {b}, got {found}")
        res[kind] = read(found[0])
    rows.append(dict(beta=float(b), meas=res["tor"]["meas"], tor=res["tor"], plaq=res["plaq"]))

variants = (("primary: eff. mass t = 1 to 2", lambda r: r["eff"].get(1)),
            ("secondary A: eff. mass t = 2 to 3", lambda r: r["eff"].get(2)),
            ("secondary B: fit window [2,5]", lambda r: (r["fit"].get((2, 5)) or (None,))[0]))
summary = {}
for name, pick in variants:
    print(f"\n{name}")
    print("beta   meas | E_T | m0 | a sqrt(sigma) own | x = n a sqrt(sigma) | n E_T | n m0 | F(+2 err) | F(central) | "
          "F model, free lattice | F model + torelon momenta | F relativistic bands")
    pts = {k: [] for k in ("offset", "central", "model", "model2", "rel")}
    for row in rows:
        ET, m0 = pick(row["tor"]), pick(row["plaq"])
        if not ET or not m0 or ET[0] <= 0 or m0[0] <= 0:
            print(f"{row['beta']:.2f} {row['meas']:6d} | no usable value")
            continue
        sigma = (ET[0] + math.pi / (3 * L)) / L
        x = n * math.sqrt(sigma)
        vals = dict(offset=F(min(3 * math.exp(-n * (ET[0] + 2 * ET[1])) + math.exp(-n * (m0[0] + 2 * m0[1])), 1)),
                    central=F(min(3 * math.exp(-n * ET[0]) + math.exp(-n * m0[0]), 1)),
                    model=F(min(3 * math.exp(-n * ET[0]) + band(m0[0], 3, False), 1)),
                    model2=F(min(3 * band(ET[0], 2, False) + band(m0[0], 3, False), 1)),
                    rel=F(min(3 * band(ET[0], 2, True) + band(m0[0], 3, True), 1)))
        for k, v in vals.items():
            pts[k].append((x, v, row["beta"]))
        print(f"{row['beta']:.2f} {row['meas']:6d} | {ET[0]:.4f}({ET[1]:.4f}) | {m0[0]:.4f}({m0[1]:.4f}) | {math.sqrt(sigma):.4f} | "
              f"{x:.3f} | {n * ET[0]:.2f} | {n * m0[0]:.2f} | {vals['offset']:.5f} | {vals['central']:.5f} | {vals['model']:.5f} | "
              f"{vals['model2']:.5f} | {vals['rel']:.5f}")
    for k, label in (("offset", "F(+2 err)"), ("central", "F(central)"), ("model", "model, free lattice dispersion"),
                     ("model2", "model with torelon momenta"), ("rel", "relativistic bands (not pre-registered)")):
        c = crossing(pts[k])
        summary[(name, k)] = c
        sides = ", ".join("above" if v > SEED else "below" for _, v, _ in sorted(pts[k], key=lambda p: p[2]))
        print(f"  crossing of 1/80, {label}: " + (f"x = {c[0]:.3f}, beta = {c[1]:.3f}" if c else f"none in the sampled range ({sides})"))

print("\nNambu-Goto check: E_T(L) against sigma L - pi/(3L) with a sqrt(sigma) = 0.1326(30) at beta 2.60, 0.1005(20) at 2.70")
for row in rows:
    ref = {2.6: 0.1326, 2.7: 0.1005}.get(round(row["beta"], 2))
    ET = row["tor"]["eff"].get(1)
    if ref and ET:
        ng = ref * ref * L - math.pi / (3 * L)
        print(f"beta {row['beta']:.2f}: E_T = {ET[0]:.4f}({ET[1]:.4f}), formula {ng:.4f}, ratio {ET[0] / ng:.3f}")
