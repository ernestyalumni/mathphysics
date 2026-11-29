#!/usr/bin/env python3
"""Replay the archived YM-N06 summaries without certifying an energy upper bound.

The input fit files are historical and are never modified.  The new reduction is
written to a separate caller-supplied directory.  ``F_plus2se_conditional`` is
only the value that the spectral formula would imply if the displayed energy
offsets were genuine deterministic upper bounds for the included distinct
states and their multiplicities were justified.  Exhaustiveness is not required
for a lower sum over included states.  Finite-period effective masses and
statistical offsets are not such bounds.
"""
import argparse
import glob
import json
import math
import re
from pathlib import Path

base = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--output-dir", type=Path, required=True,
                    help="new directory for reduction-audit.json; archived outputs are not overwritten")
args = parser.parse_args()
resolved_output = args.output_dir.resolve()
if resolved_output == base or base in resolved_output.parents:
    parser.error("--output-dir must be separate from the archived evidence directory")
args.output_dir.mkdir(parents=True, exist_ok=True)
out_path = args.output_dir / "reduction-audit.json"
if out_path.exists():
    parser.error(f"refusing to overwrite {out_path}")


def num(tok):
    """Parse 1.517(16) as (1.517, 0.016)."""
    match = re.fullmatch(r"(-?\d+)\.(\d+)\((\d+)\)", tok)
    if not match:
        return None
    value = float(match[1] + "." + match[2])
    return value, int(match[3]) * 10 ** (-len(match[2]))


def read(path):
    out = {"meas": None, "eff": {}, "fit": {}}
    for line in Path(path).read_text().splitlines():
        if line.startswith("T="):
            out["meas"] = int(re.search(r"measurements=(\d+)", line)[1])
        if line.startswith("effective mass"):
            for t, tok in re.findall(r"t=(\d+): (\S+)", line):
                out["eff"][int(t)] = num(tok)
        match = re.match(r"\s+\[(\d),(\d)\]: am = (\S+)\s+chi2/dof = (\S+)", line)
        if match:
            out["fit"][(int(match[1]), int(match[2]))] = (num(match[3]), match[4], "noise" in line)
    return out


def F(s):
    return math.log((1 + s) ** 2 / (1 + s * s))


# a*sqrt(sigma): the archived replay's Teper hep-th/9812187 Table 10 inputs.
# Missing entries use logarithmic interpolation/extrapolation and are flagged.
# These independent comparison scales are not the same-energy scales in analyze2.py.
asig = {2.2: 0.4690, 2.3: 0.3690, 2.4: 0.2660, 2.5: 0.1881}


def a_sigma(beta):
    if beta in asig:
        return asig[beta], "", "Teper-table archived replay input"
    keys = sorted(asig)
    if beta < keys[0]:
        lo, hi = keys[0], keys[1]
    elif beta > keys[-1]:
        lo, hi = keys[-2], keys[-1]
    else:
        lo = max(k for k in keys if k < beta)
        hi = min(k for k in keys if k > beta)
    value = math.exp(math.log(asig[lo]) + (beta - lo) / (hi - lo)
                     * (math.log(asig[hi]) - math.log(asig[lo])))
    return value, "*", "log-interpolated/extrapolated comparison scale"


rows = []
for n, L, where, pattern in (
    (4, 8, "mac", "t-8x16-{b}-{k}.fit.txt"),
    (6, 12, "desktop", "t-12x16-{b}-*-{k}.fit.txt"),
    (8, 16, "desktop", "t-16x16-{b}-*-{k}.fit.txt"),
):
    betas = sorted({re.search(r"x16-(\d\.\d\d)", f)[1]
                    for f in glob.glob(str(base / ("fits-" + where) / f"t-{L}x16-*"))})
    for beta_text in betas:
        result = {}
        for kind in ("tor", "plaq"):
            matches = glob.glob(str(base / ("fits-" + where) / pattern.format(b=beta_text, k=kind)))
            if len(matches) != 1:
                raise RuntimeError(f"expected one {kind} fit for n={n}, beta={beta_text}; got {matches}")
            result[kind] = read(matches[0])
        ET, m0 = result["tor"]["eff"][1], result["plaq"]["eff"][1]
        row = dict(n=n, L=L, beta=float(beta_text), meas=result["tor"]["meas"], ET=ET, m0=m0,
                   ET25=result["tor"]["fit"].get((2, 5)), ET13=result["tor"]["fit"].get((1, 3)),
                   m25=result["plaq"]["fit"].get((2, 5)), m13=result["plaq"]["fit"].get((1, 3)))
        if ET and m0:
            hi_T, hi_M = ET[0] + 2 * ET[1], m0[0] + 2 * m0[1]
            row["s_plus2se"] = 3 * math.exp(-n * hi_T) + math.exp(-n * hi_M)
            row["s_central"] = 3 * math.exp(-n * ET[0]) + math.exp(-n * m0[0])
            row["F_plus2se_conditional"] = F(min(row["s_plus2se"], 1))
            row["F_central_conditional"] = F(min(row["s_central"], 1))
        row["asig"], row["flag"], row["scale_provenance"] = a_sigma(float(beta_text))
        row["phys"] = n * row["asig"]
        rows.append(row)

with out_path.open("x") as stream:
    stream.write(json.dumps(rows, indent=1) + "\n")


def fmt(value):
    return "nan" if not value else f"{value[0]:.4f}({value[1]:.4f})"


def fmt_fit(value):
    if not value:
        return "-"
    if not value[0]:
        return "nan"
    return f"{value[0][0]:.3f}({value[0][1]:.3f}) chi2 {value[1]}" + (" NOISE" if value[2] else "")


print("n L beta meas | E_T eff(1) | m0 eff(1) | s(+2SE) | conditional F(+2SE) | conditional F(central) | n*a*sqrt(sigma) comparison")
print("Conditional means: valid only for genuine energy upper bounds and justified multiplicities of the included distinct states; no exclusion is inferred.")
for row in rows:
    relation = "offset above" if row.get("F_plus2se_conditional", 0) > 1 / 80 else "offset at or below"
    print(f"{row['n']} {row['L']:2d} {row['beta']:.2f} {row['meas']:8d} | {fmt(row['ET'])} | {fmt(row['m0'])} | "
          f"{row.get('s_plus2se', float('nan')):.5f} | {row.get('F_plus2se_conditional', float('nan')):.5f} | "
          f"{row.get('F_central_conditional', float('nan')):.5f} | {row['phys']:.2f}{row['flag']} | {relation} 1/80")
print("\nsecondary windows: E_T [2,5] | E_T [1,3] | m0 [2,5] | m0 [1,3]")
for row in rows:
    print(f"{row['n']} {row['beta']:.2f} | {fmt_fit(row['ET25'])} | {fmt_fit(row['ET13'])} | "
          f"{fmt_fit(row['m25'])} | {fmt_fit(row['m13'])}")
print("\nNambu-Goto comparison with independent Teper-scale inputs (not the same-energy scale used in analyze2.py):")
for row in rows:
    if row["ET"]:
        sigma = row["asig"] ** 2
        ng = sigma * row["L"] - math.pi / (3 * row["L"])
        print(f"{row['n']} {row['beta']:.2f} L*a*sqrt(sigma)={row['L'] * row['asig']:.2f}{row['flag']}  "
              f"E_T={row['ET'][0]:.4f}  NG={ng:.4f}  ratio={row['ET'][0] / ng:.3f}")
print(f"\nwrote new replay: {out_path}")
