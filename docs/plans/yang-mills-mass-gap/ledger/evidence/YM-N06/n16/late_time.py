#!/usr/bin/env python3
"""YM-N06 at n = 16: checks written AFTER the fits were read (2026-11-29). Nothing here was pre-registered.

Usage: python3 -B late_time.py <fits directory>

1. The torelon and glueball energy estimates at every time separation, against an independent scale
   (Teper, hep-th/9812187, Table 10: a sqrt(sigma) = 0.1881(28), 0.1326(30), 0.1005(20) at beta = 2.5, 2.6, 2.7;
   logarithmic interpolation at 2.55 and 2.65).
2. The identity behind the "same-energy" variable: with a^2 sigma = (E_T + pi/(3L))/L and L = 2n,
   x^2 = (n a sqrt(sigma))^2 = (n E_T + pi/6)/2, so 3 exp(-n E_T) = 3 exp(pi/6 - 2 x^2) for every n, coupling and
   estimator of E_T.
3. The crossings of the pre-registered statistics, restated in the independent scale.
4. The same two-state statistic with energies from later fit windows, and the same sum with relativistic bands.

Every number is a statistic of sampled correlators (YM-O07); none is a certified bound. Standard library only.
"""
import itertools
import math
import re
import sys
from pathlib import Path

N, L, SEED = 16, 32, 1 / 80
S_STAR = 0.0062895
TEPER = {2.5: (0.1881, 0.0028), 2.6: (0.1326, 0.0030), 2.7: (0.1005, 0.0020)}
fits = Path(sys.argv[1])


def F(s):
    return math.log((1 + s) ** 2 / (1 + s * s))


def scale(beta):
    """a sqrt(sigma): Teper's value at a tabulated coupling, else logarithmic interpolation or extrapolation."""
    keys = sorted(TEPER)
    lo = max([k for k in keys if k <= beta + 1e-9][-1:] or keys[:1])
    hi = min([k for k in keys if k > lo + 1e-9 and k >= beta - 1e-9][:1] or keys[-1:])
    if abs(lo - hi) < 1e-9:
        lo = keys[keys.index(hi) - 1]
    f = (beta - lo) / (hi - lo)
    return math.exp((1 - f) * math.log(TEPER[lo][0]) + f * math.log(TEPER[hi][0]))


def num(tok):
    m = re.fullmatch(r"(-?\d+)\.(\d+)\((\d+)\)", tok)
    return (float(m[1] + "." + m[2]), int(m[3]) * 10 ** (-len(m[2]))) if m else None


def read(path):
    out = {"eff": {}, "cosh": {}, "fit": {}}
    for line in Path(path).read_text().splitlines():
        for key, head in (("eff", "effective mass"), ("cosh", "cosh eff. mass")):
            if line.startswith(head):
                for t, tok in re.findall(r"t=(\d+): (\S+)", line):
                    out[key][int(t)] = num(tok)
        m = re.match(r"\s+\[(\d),(\d)\]: am = (\S+)\s+chi2/dof = (\S+)", line)
        if m:
            out["fit"][(int(m[1]), int(m[2]))] = (num(m[3]), m[4])
    return out


def band(mass, dims):
    total = 0.0
    for k in itertools.product(range(L), repeat=dims):
        p2 = sum((2 * math.pi * min(x, L - x) / L) ** 2 for x in k)
        total += math.exp(-N * math.sqrt(mass * mass + p2))
    return total


def crossing(points):
    """Log-linear crossing of SEED in beta; points are (beta, value)."""
    points = sorted(points)
    for (b1, v1), (b2, v2) in zip(points, points[1:]):
        if (v1 - SEED) * (v2 - SEED) < 0:
            return b1 + (math.log(SEED) - math.log(v1)) / (math.log(v2) - math.log(v1)) * (b2 - b1)
    return None


betas = ("2.55", "2.60", "2.65", "2.70")
data = {b: {k: read(fits / f"t-{L}x16-{b}-{k}.fit.txt") for k in ("tor", "plaq")} for b in betas}

print("1. Energy estimates against the independent scale")
print("   torelon: E_T / (sigma L - pi/(3L)); the formula carries the scale error, 4.8% at 2.60 and 4.4% at 2.70")
for b in ("2.60", "2.70"):
    a, da = TEPER[float(b)]
    ng = a * a * L - math.pi / (3 * L)
    dng = 2 * a * da * L
    cells = [f"log ratio t={t}: {data[b]['tor']['eff'][t][0] / ng:.3f}" for t in (1, 2, 3)]
    cells += [f"cosh t={t}: {data[b]['tor']['cosh'][t][0] / ng:.3f}({data[b]['tor']['cosh'][t][1] / ng:.3f})" for t in (3, 4, 5, 6)]
    for w in ((3, 6), (4, 7), (4, 8), (5, 8)):
        v, chi = data[b]["tor"]["fit"][w]
        cells.append(f"fit {list(w)}: {v[0] / ng:.3f}({v[1] / ng:.3f}) chi2/dof {chi}")
    print(f"   beta {b}: formula {ng:.4f}({dng:.4f}) | " + " | ".join(cells))
print("   glueball: m0 / sqrt(sigma) with the same scale (interpolated at 2.55 and 2.65)")
for b in betas:
    a = scale(float(b))
    cells = [f"t={t}: {data[b]['plaq']['eff'][t][0] / a:.2f}" for t in (1, 2)]
    for w in ((3, 6), (4, 7), (4, 8), (5, 8)):
        v, chi = data[b]["plaq"]["fit"][w]
        cells.append(f"fit {list(w)}: {v[0] / a:.2f}({v[1] / a:.2f}) chi2/dof {chi}")
    print(f"   beta {b}: a sqrt(sigma) = {a:.4f} | " + " | ".join(cells))

print("\n2. The same-energy variable is a function of n E_T alone: x^2 = (n E_T + pi/6)/2")
x_t = math.sqrt((math.log(3 / S_STAR) + math.pi / 6) / 2)
print(f"   torelon term alone reaches s* = {S_STAR} at n E_T = {math.log(3 / S_STAR):.3f}, that is x = {x_t:.3f}, for every n")
for b in betas:
    e = data[b]["tor"]["eff"][1][0]
    own = N * math.sqrt((e + math.pi / (3 * L)) / L)
    print(f"   beta {b}: n a sqrt(sigma) from the scale definition {own:.4f}, sqrt((n E_T + pi/6)/2) = {math.sqrt((N * e + math.pi / 6) / 2):.4f}")
print("   two-state continuum curve 3 exp(pi/6 - 2 x^2) + exp(-r x) = s*, with r = m0/sqrt(sigma):")
for r in (3.4, 3.6, 3.74, 3.9, 6.0):
    lo, hi = 1.5, 2.5
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if 3 * math.exp(math.pi / 6 - 2 * mid * mid) + math.exp(-r * mid) > S_STAR else (lo, mid)
    print(f"   r = {r}: x = {lo:.3f}")

print("\n3. Pre-registered statistics, crossing restated in the independent scale (n a sqrt(sigma), Teper)")
variants = (("primary, t = 1", lambda r: r["eff"][1]), ("secondary A, t = 2", lambda r: r["eff"][2]),
            ("secondary B, window [2,5]", lambda r: r["fit"][(2, 5)][0]))
late = tuple((f"window {list(w)}", (lambda w: lambda r: r["fit"][w][0])(w)) for w in ((3, 6), (4, 7), (4, 8), (5, 8)))
print(f"   scale at the sampled couplings: " + ", ".join(f"{b}: x = {N * scale(float(b)):.3f}" for b in betas))


def table(variants, bands):
    for name, pick in variants:
        off, cen, rel = [], [], []
        for b in betas:
            et, m0 = pick(data[b]["tor"]), pick(data[b]["plaq"])
            off.append((float(b), F(min(3 * math.exp(-N * (et[0] + 2 * et[1])) + math.exp(-N * (m0[0] + 2 * m0[1])), 1))))
            cen.append((float(b), F(min(3 * math.exp(-N * et[0]) + math.exp(-N * m0[0]), 1))))
            if bands:
                rel.append((float(b), F(min(3 * band(et[0], 2) + band(m0[0], 3), 1))))
        print(f"   {name}")
        for label, pts in (("F(+2 err)", off), ("F(central)", cen), ("F relativistic bands", rel)):
            if not pts:
                continue
            c = crossing(pts)
            values = ", ".join(f"{v:.5f}" for _, v in pts)
            where = f"beta = {c:.3f}, x = {N * scale(c):.3f}" if c else (
                f"none; below 1/80 through beta 2.70, so x < {N * scale(2.7):.3f}" if pts[-1][1] < SEED else
                f"none; above 1/80 from beta 2.55, so x > {N * scale(2.55):.3f}")
            print(f"     {label:22s} at beta 2.55, 2.60, 2.65, 2.70: {values} | crossing: {where}")


table(variants, False)

print("\n4. Not pre-registered: the same statistic with energies from later fit windows; and with relativistic bands")
for b in betas:
    cells = []
    for w in ((3, 6), (4, 7), (4, 8), (5, 8)):
        et, m0 = data[b]["tor"]["fit"][w][0], data[b]["plaq"]["fit"][w][0]
        cells.append(f"{list(w)}: E_T {et[0]:.4f}({et[1]:.4f}) m0 {m0[0]:.4f}({m0[1]:.4f})")
    print(f"   beta {b}: " + " | ".join(cells))
table(late, True)
