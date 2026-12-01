#!/usr/bin/env python3
"""YM-N07b at n = 12: completeness, thermalization and replica consistency of the raw `dispersion_scan` streams.

Usage: python3 -B streams.py <run directory>
The run directory holds laptop/ and desktop/ with the streams d-24x16-<beta>-<seed>-disp.tsv and queue.log.

Written 2026-11-30 after the runs ended; nothing here was pre-registered. Per bin of 100 measurements it reads three
vacuum observables:
  plaq     the spatial plaquette, (1/2) tr, averaged over the lattice (GB line, level 0, divided by the bin size);
  plaq16   the same after 16 APE steps (GB line, level 3);
  tor16    the zero-momentum torelon correlator at separation 0 after 16 APE steps, averaged over the three directions
           (P line of class 0, entry A_33(0)); the slowest of the three.
Errors come from blocks of 10 bins (5000 updates). Standard library only.
"""
import math
import re
import sys
from pathlib import Path

run = Path(sys.argv[1])
TMAX = 8
A33_0 = 9 * (TMAX + 1)  # index of A_33(t = 0) among the sums of A_ij(t), i <= j, t = 0..TMAX
BLOCK = 10
EARLY = 10


def read(path):
    head, g_classes, p_classes = None, 0, 0
    per_bin, series, last_ok = {}, {"plaq": [], "plaq16": [], "tor16": []}, True
    with open(path, "rb") as f:
        f.seek(-1, 2)
        last_ok = f.read(1) == b"\n"
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                w = line.split()
                if w[1] == "dispersion_scan":
                    head = dict(kv.split("=") for kv in w[2:] if "=" in kv)
                elif w[1] == "G":
                    g_classes += 1
                elif w[1] == "P":
                    p_classes += 1
                continue
            kind, b, c, n, rest = line.split("\t", 4)
            b, n = int(b), int(n)
            cnt = per_bin.setdefault(b, {"G": 0, "P": 0, "GB": 0, "n": set()})
            cnt[kind] += 1
            cnt["n"].add(n)
            if kind == "GB":
                v = [float(x) for x in rest.split("\t")]
                series["plaq"].append(v[0] / n)
                series["plaq16"].append(v[3] / n)
            elif kind == "P" and c == "0":
                v = rest.split("\t")
                series["tor16"].append(float(v[A33_0]) / n)
    return head, g_classes, p_classes, per_bin, series, last_ok


def blocks(x):
    m = len(x) // BLOCK
    return [sum(x[i * BLOCK:(i + 1) * BLOCK]) / BLOCK for i in range(m)]


def mean_err(x):
    b = blocks(x)
    mu = sum(b) / len(b)
    return mu, math.sqrt(sum((y - mu) ** 2 for y in b) / (len(b) - 1) / len(b))


def lag1(x):
    mu = sum(x) / len(x)
    num = sum((x[i] - mu) * (x[i + 1] - mu) for i in range(len(x) - 1))
    return num / sum((y - mu) ** 2 for y in x)


exits = {}
for machine in ("laptop", "desktop"):
    for line in (run / machine / "queue.log").read_text().splitlines():
        m = re.match(r"(d-24x16-[\d.]+-\d+) exit (\d+)", line)
        if m:
            exits[m[1]] = int(m[2])

print("1. Completeness. Exit 124 is the pre-registered 10-hour stop (timeout); 143 a stream stopped by hand.")
rows = {}
for machine in ("laptop", "desktop"):
    for path in sorted((run / machine).glob("d-24x16-*-disp.tsv")):
        tag = path.name[:-len("-disp.tsv")]
        beta, seed = tag.split("-")[2], tag.split("-")[3]
        head, ng, npc, per_bin, series, last_ok = read(path)
        bins = sorted(per_bin)
        contiguous = bins == list(range(len(bins)))
        whole = all(c["G"] == ng and c["P"] == npc and c["GB"] == 1 and c["n"] == {int(head["bin"])} for c in per_bin.values())
        rows[tag] = dict(machine=machine, beta=beta, seed=seed, series=series)
        print(f"   {machine:7s} beta {beta} seed {seed}: exit {exits.get(tag)}, {len(bins)} bins of {head['bin']} "
              f"= {len(bins) * int(head['bin'])} measurements after {head['therm']} thermalization updates "
              f"(every {head['every']} updates); bins contiguous {contiguous}; every bin whole ({ng} G, {npc} P, 1 GB "
              f"lines) {whole}; file ends with a newline {last_ok}")
print("   Streams stopped by hand before analysis (laptop 8743, 8744, 8747, 8748 after 20 minutes) are not in the run")
print("   directories read here and are not analyzed.")

print(f"\n2. Thermalization: mean of the first {EARLY} bins (the first 1000 measurements, 5000 updates after the")
print(f"   thermalization) against the mean of the bins from {2 * EARLY} on; difference in units of the combined error")
print("   (blocks of 10 bins; the first 10 bins form one block, so its error is that of a typical block). And the")
print("   lag-one autocorrelation of the bin means over the whole stream.")
for obs in ("plaq", "plaq16", "tor16"):
    print(f"   {obs}:")
    for tag, r in rows.items():
        x = r["series"][obs]
        rest = x[2 * EARLY:]
        mu_rest, e_rest = mean_err(rest)
        early = sum(x[:EARLY]) / EARLY
        e_block = math.sqrt(sum((y - mu_rest) ** 2 for y in blocks(rest)) / (len(blocks(rest)) - 1))
        z = (early - mu_rest) / math.hypot(e_block, e_rest)
        r.setdefault("z", {})[obs] = z
        print(f"     {r['machine']:7s} {r['beta']} {r['seed']}: first {early:.7f}  later {mu_rest:.7f}({e_rest * 1e7:.0f}e-7)  "
              f"z {z:+.2f}  lag-1 autocorrelation {lag1(x):+.3f}")

print("\n3. Replica consistency: stream means over all bins, and chi^2 per degree of freedom about their weighted mean")
for beta in ("2.47", "2.52"):
    for obs in ("plaq", "plaq16", "tor16"):
        vals = [(tag, *mean_err(r["series"][obs])) for tag, r in rows.items() if r["beta"] == beta]
        w = [1 / e ** 2 for _, _, e in vals]
        mu = sum(wi * v for wi, (_, v, _) in zip(w, vals)) / sum(w)
        chi2 = sum(((v - mu) / e) ** 2 for _, v, e in vals)
        cells = "  ".join(f"{tag.split('-')[3]} {v:.7f}({e * 1e7:.0f})" for tag, v, e in vals)
        print(f"   beta {beta} {obs:6s}: {cells}  | mean {mu:.7f}  chi2/dof {chi2 / (len(vals) - 1):.2f} ({len(vals) - 1} dof)")
zs = [abs(z) for r in rows.values() for z in r["z"].values()]
print(f"\nLargest |z| of section 2 over {len(zs)} stream-observable pairs: {max(zs):.2f}; number above 2: {sum(z > 2 for z in zs)}; "
      f"above 3: {sum(z > 3 for z in zs)}")
