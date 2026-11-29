#!/usr/bin/env python3
"""Exploratory YM-N06 crossing replay using same-energy-derived lattice scales.

All inputs are archived central values and their printed fit errors.  No raw
streams are read here, so no production uncertainty or cross-ensemble
correlation is propagated.  The two-standard-error offset is not an upper
confidence bound.  Momentum crossings are evaluations of a heuristic spectral
model, never evidence for or against existence of a seed.
"""
import argparse
import ast
import itertools
import json
import math
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--reduction", type=Path, required=True, help="reduction-audit.json from analyze.py")
parser.add_argument("--output-dir", type=Path, required=True, help="separate directory for crossings-audit.json")
args = parser.parse_args()
base = Path(__file__).resolve().parent
resolved_output = args.output_dir.resolve()
if resolved_output == base or base in resolved_output.parents:
    parser.error("--output-dir must be separate from the archived evidence directory")
args.output_dir.mkdir(parents=True, exist_ok=True)
out_path = args.output_dir / "crossings-audit.json"
if out_path.exists():
    parser.error(f"refusing to overwrite {out_path}")
rows = json.loads(args.reduction.read_text())
required = {"s_plus2se", "F_plus2se_conditional"}
if any(not required.issubset(row) for row in rows):
    parser.error("the input lacks corrected offset labels; run the current analyze.py first")

def F(s):
    return math.log((1 + s) ** 2 / (1 + s * s))


def value(pair):
    return ast.literal_eval(pair) if isinstance(pair, str) else pair  # legacy archived tuple representation only


THRESHOLD = 1 / 80


def disp_sum(mass, n, L, dims):
    """Sum exp(-n E(p)) over lattice momenta, with cosh E=cosh m+sum(1-cos p_i)."""
    total = 0.0
    for momenta in itertools.product(range(L), repeat=dims):
        cosh_energy = math.cosh(mass) + sum(1 - math.cos(2 * math.pi * k / L) for k in momenta)
        total += math.exp(-n * math.acosh(cosh_energy))
    return total


out = []
for row in rows:
    n, L = row["n"], row["L"]
    ET, m0 = value(row["ET"]), value(row["m0"])
    # Leading Nambu-Goto inversion from the same measured torelon energy.
    # This is not an independent Teper-scale comparison.
    sigma = (ET[0] + math.pi / (3 * L)) / L
    x = n * math.sqrt(sigma)
    s_plus = row["s_plus2se"]
    glueball_momenta = 3 * math.exp(-n * ET[0]) + disp_sum(m0[0], n, L, 3)
    all_momenta = 3 * disp_sum(ET[0], n, L, 2) + disp_sum(m0[0], n, L, 3)
    out.append(dict(
        n=n, beta=row["beta"], x=x, asig=math.sqrt(sigma),
        F_plus2se_conditional=F(min(s_plus, 1)),
        F_glueball_momentum_model=F(min(glueball_momenta, 1)),
        F_transverse_momentum_model=F(min(all_momenta, 1)),
        nET=n * ET[0], nm=n * m0[0],
    ))

print("n beta  a*sqrt(sigma)_same-energy  n*a*sqrt(sigma)  n*E_T  n*m0  conditional_F(+2SE)  F(glueball-momentum model)  F(+torelon-momentum model)")
print("Exploratory central-value replay only: no production uncertainty, certified energy upper bound, or seed-existence inference.")
for item in out:
    print(f"{item['n']} {item['beta']:.2f}  {item['asig']:.4f}  {item['x']:.3f}  {item['nET']:.2f}  {item['nm']:.2f}  "
          f"{item['F_plus2se_conditional']:.5f}  {item['F_glueball_momentum_model']:.5f}  {item['F_transverse_momentum_model']:.5f}")


def crossing(n, key):
    """First log-linear crossing in the sampled range, or None (not nonexistence)."""
    points = sorted(
        ((item["x"], item[key], item["beta"]) for item in out if item["n"] == n),
        key=lambda point: point[2],
    )
    for (x1, v1, b1), (x2, v2, b2) in zip(points, points[1:]):
        if v1 <= 0 or v2 <= 0:
            continue
        if v1 == THRESHOLD:
            return x1, b1
        if v2 == THRESHOLD:
            return x2, b2
        if (v1 - THRESHOLD) * (v2 - THRESHOLD) < 0:
            fraction = (math.log(THRESHOLD) - math.log(v1)) / (math.log(v2) - math.log(v1))
            return x1 + fraction * (x2 - x1), b1 + fraction * (b2 - b1)
    return None


print("\nSampled-range crossings of 1/80 (log-linear interpolation): n  x=n*a*sqrt(sigma)_same-energy  beta")
results = {}
for key in ("F_plus2se_conditional", "F_glueball_momentum_model", "F_transverse_momentum_model"):
    for n in (4, 6, 8):
        found = crossing(n, key)
        results[f"{key}-{n}"] = found
        print(key, n, "none in sampled range" if not found else f"{found[0]:.3f}  {found[1]:.3f}")

payload = {
    "status": "exploratory central-value replay; not a certified bound and not production uncertainty",
    "scale": "leading Nambu-Goto inversion of the same measured torelon energy; independent of Teper-scale inputs only in provenance, not statistically",
    "uncertainty": "not propagated in this replay; use resample.py with paired raw blocks and only independently justified cross-ensemble alignment groups",
    "crossing_interpretation": "a sampled-range heuristic crossing only; neither seed existence nor nonexistence follows",
    "crossings": results,
}
with out_path.open("x") as stream:
    stream.write(json.dumps(payload, indent=1) + "\n")
print(f"\nwrote new replay: {out_path}")
