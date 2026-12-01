#!/usr/bin/env python3
"""Audit the two N07b combined fits with LAPACK's symmetric definite pencil solver.

Usage: python3 audit.py RAW_DIR EVIDENCE_DIR OUTPUT_DIR
RAW_DIR has laptop/ and desktop/. EVIDENCE_DIR is the frozen n07b subdirectory.
The correlators are read directly. Frozen fitted values enter only at comparison.
"""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import re
import time

import numpy as np
import scipy
from scipy.linalg import eigh, LinAlgError

COUPLINGS = ("2.47", "2.52")
SEEDS = {"2.47": ((8741, 8742), (8751, 8752, 8753, 8754)),
         "2.52": ((8745, 8746), (8755, 8756, 8757, 8758))}
LOW_MOMENTA = ((0, 0, 1), (0, 1, 1), (1, 1, 1))
TRI = np.triu_indices(4)
GROUPS_PER_CHAIN = 4
SHORT = 12


def jk_error(replicates):
    return np.std(replicates, axis=0, ddof=0) * math.sqrt(len(replicates) - 1)


def read_chain(raw, relative, beta, seed, digest):
    """Reject incomplete, misindexed or inconsistent bins, including trimmed tails."""
    file = raw / relative
    hashed = hashlib.sha256()
    headers = []
    keys = []
    row_ids = {}
    count = 0
    with file.open("rb") as f:
        for line in f:
            hashed.update(line)
            if line.startswith(b"#"):
                fields = line.decode().split()
                if fields[1] == "dispersion_scan":
                    headers.append(dict(field.split("=") for field in fields[2:]))
                else:
                    ch, i = fields[1], int(fields[2])
                    assert ch in ("G", "P") and (ch, i) not in row_ids
                    row_ids[ch, i] = len(keys)
                    keys.append((ch, i, tuple(map(int, fields[3:-1])), int(fields[-1])))
            elif line.startswith(b"GB\t"):
                count += 1
    assert hashed.hexdigest() == digest and len(headers) == 1
    h = headers[0]
    for name, expected in (("L", "24"), ("T", "16"), ("beta", beta), ("seed", str(seed)),
                           ("bin", "100"), ("therm", "2000"), ("every", "5"), ("tmax", "8")):
        assert h[name] == expected, (relative, name)
    assert h["levels"] == "0,4,8,16" and count >= GROUPS_PER_CHAIN
    per = count // GROUPS_PER_CHAIN
    sums = np.zeros((GROUPS_PER_CHAIN, len(keys), 10, 4))
    ones = np.zeros((GROUPS_PER_CHAIN, 4))
    seen = set()
    completed = 0
    with file.open("rb") as f:
        for line in f:
            if line.startswith(b"#"):
                continue
            s, ib, ic, m, values = line.split(b"\t", 4)
            assert line.endswith(b"\n") and int(ib) == completed and int(m) == 100
            group = completed // per
            vec = np.fromstring(values.decode(), sep="\t")
            assert np.isfinite(vec).all()
            if s == b"GB":
                assert len(seen) == len(keys) and len(vec) == 4 and int(ic) == 0
                if group < GROUPS_PER_CHAIN:
                    ones[group] += vec
                seen.clear()
                completed += 1
            else:
                row = row_ids[s.decode(), int(ic)]
                assert row not in seen and len(vec) == 90
                seen.add(row)
                if group < GROUPS_PER_CHAIN:
                    sums[group, row] += vec.reshape(10, 9)[:, :4]
    assert completed == count and not seen
    sizes = [100 * per] * GROUPS_PER_CHAIN
    summary = {"path": relative, "sha256": digest, "available_bins": count,
               "used_bins": per * GROUPS_PER_CHAIN, "group_measurements": sizes}
    return keys, sums, ones, sizes, summary


def fit(raw, beta, hashes):
    chains = []
    for mode, seeds in zip(("laptop", "desktop"), SEEDS[beta]):
        for seed in seeds:
            rel = f"{mode}/d-24x16-{beta}-{seed}-disp.tsv"
            chains.append(read_chain(raw, rel, beta, seed, hashes[rel]))
    keys = chains[0][0]
    assert all(ch[0] == keys for ch in chains)
    groups = np.concatenate([ch[1] for ch in chains])
    vacuum = np.concatenate([ch[2] for ch in chains])
    sizes = np.concatenate([ch[3] for ch in chains])
    ns = np.r_[sizes.sum(), sizes.sum() - sizes]
    means = np.concatenate([groups.sum(axis=0, keepdims=True),
                            groups.sum(axis=0) - groups]) / ns[:, None, None, None]
    vmean = np.vstack([vacuum.sum(axis=0), vacuum.sum(axis=0) - vacuum]) / ns[:, None]
    zero = keys.index(next(x for x in keys if x[0] == "G" and x[2] == (0, 0, 0)))
    means[:, zero, :, :] -= (vmean[:, TRI[0]] * vmean[:, TRI[1]])[:, :, None]
    mass = np.full((len(ns), len(keys), 3), np.nan)
    one_level = np.zeros(len(keys), dtype=bool)
    for row in range(len(keys)):
        # Refit the largest generalized eigenvector after each group deletion.
        mats = np.empty((len(ns), 4, 4, 4))
        mats[:, :, TRI[0], TRI[1]] = means[:, row].transpose(0, 2, 1)
        mats[:, :, TRI[1], TRI[0]] = means[:, row].transpose(0, 2, 1)
        try:
            vecs = np.stack([eigh(row_mats[1], row_mats[0], driver="gvd",
                                   check_finite=False)[1][:, -1] for row_mats in mats])
            proj = np.einsum("si,stij,sj->st", vecs, mats, vecs)
        except LinAlgError:
            one_level[row] = True
            proj = mats[:, :, 3, 3]
        valid = (proj[:, :-1] > 0) & (proj[:, 1:] > 0)
        np.log(np.divide(proj[:, :-1], proj[:, 1:], where=valid), where=valid,
               out=mass[:, row, :])
    se = jk_error(mass[1:])
    finite = np.isfinite(mass).all(axis=0)
    use_e1 = finite[:, 1] & (se[:, 1] <= .1)
    chosen = np.where(use_e1, 1, 0)
    usable = use_e1 | finite[:, 0]
    E = mass[:, np.arange(len(keys)), chosen][:, usable]
    weights = np.array([mult * (3 if ch == "P" else 1) for ch, _, _, mult in keys])
    primary = np.exp(-SHORT * E) @ weights[usable]
    frac = sizes / sizes.sum()
    pseudo = (primary[0] - (1 - frac)*primary[1:]) / frac
    unequal_diagnostic = np.sqrt(np.sum(frac*(pseudo - frac @ pseudo)**2) / (len(pseudo)-1))
    p4 = []
    for k in LOW_MOMENTA:
        row = next(j for j, x in enumerate(keys) if x[0] == "G" and x[2] == k)
        dispersion = np.sqrt(mass[:, zero, 1]**2 + (2*np.pi/24)**2 * sum(n*n for n in k))
        excess = 100*(mass[:, row, 1]/dispersion - 1)
        p4.append({"momentum": k, "E1": float(mass[0, row, 1]), "E1_se": float(se[row, 1]),
                   "deviation_percent": float(excess[0]), "class_only_se_percent": float(100*se[row, 1]/dispersion[0]),
                   "paired_jk_se_percent": float(jk_error(excess[1:]))})
    return dict(primary=float(primary[0]), se=float(jk_error(primary[1:])),
                unequal_group_se_diagnostic=float(unequal_diagnostic),
                leave_group_sums=primary[1:].tolist(), available_raw_bins=sum(c[-1]["available_bins"] for c in chains),
                measurements_kept=int(ns[0]), groups=len(sizes), omitted_E0=int((~usable).sum()),
                fallback_E0=int((~use_e1).sum()), one_level=int(one_level.sum()), P4=p4,
                P3_side="above" if primary[0]>.0062895 else "below",
                P4_all_within_3_percent=all(abs(x["deviation_percent"])<=3 for x in p4),
                streams=[ch[-1] for ch in chains]), (keys,mass[0],se,one_level)


def compare(evidence, beta, summary, details):
    keys, energies, errors, one_level = details
    table = (evidence / "fits" / "combined" / f"d-24x16-{beta}.fit.txt").read_text()
    row_pattern = re.compile(r"^([GP])\s+(\d+)\s+\(([\d,]+)\)\s+(\d+)\s+[\d.]+\s+(.+)$", re.M)
    cell_pattern = re.compile(r"(-?[\d.]+)\(\s*(\d+)\)|(?<!\S)-(?!\S)")
    indices = {(channel, index): j for j, (channel, index, _, _) in enumerate(keys)}
    discrepancies = []
    checked = 0
    rows = set()
    for match in row_pattern.finditer(table):
        channel, index, momentum, multiplicity, tail = match.groups()
        row = indices[channel, int(index)]
        assert row not in rows
        rows.add(row)
        assert keys[row][2] == tuple(map(int, momentum.split(",")))
        assert keys[row][3] == int(multiplicity)
        if bool(one_level[row]) != ("1lvl" in tail):
            discrepancies.append([channel, int(index), "one-level"])
        cells = cell_pattern.findall(tail)
        assert len(cells) == 3
        for time_index, (value, error) in enumerate(cells):
            checked += 1
            energy, se = energies[row, time_index], errors[row, time_index]
            expected = ("", "")
            if math.isfinite(energy) and math.isfinite(se):
                expected = (f"{energy:.4f}", f"{se * 1e4:.0f}")
            if expected != (value, error):
                discrepancies.append([channel, int(index), time_index, value, error, *expected])
    assert len(rows) == len(keys)
    published = re.search(
        r"^G and P bands measured, E_1 \((\d+) classes on E_0\)\s+s = ([\d.]+)\(([\d.]+)\)",
        table, re.M,
    )
    assert published
    summary["publication_check"] = {
        "all_class_time_cells_checked": checked,
        "classes": len(keys),
        "discrepancies": discrepancies,
        "all_displayed_E_and_se_match": not discrepancies,
        "primary_and_se_match": (f"{summary['primary']:.6f}", f"{summary['se']:.6f}") == published.groups()[1:],
        "fallback_count_matches": summary["fallback_E0"] == int(published[1]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("raw", "evidence", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    hashes = {}
    for line in (args.evidence / "STREAMS.sha256").read_text().splitlines():
        digest, path = line.split()
        hashes[path] = digest
    start = time.monotonic()
    results = {}
    passed = True
    for beta in COUPLINGS:
        summary, details = fit(args.raw, beta, hashes)
        compare(args.evidence, beta, summary, details)
        results[beta] = summary
        checks = summary["publication_check"]
        passed &= all(checks[key] for key in ("all_displayed_E_and_se_match", "primary_and_se_match", "fallback_count_matches"))
        print(beta, summary["primary"], summary["se"], len(checks["discrepancies"]), flush=True)
    receipt = {
        "wall_seconds": time.monotonic() - start,
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "results": results,
    }
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "combined-audit.json").write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    if not passed:
        raise SystemExit("Frozen combined fit differs from the independent refit")


if __name__ == "__main__":
    main()
