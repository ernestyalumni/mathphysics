#!/usr/bin/env python3
"""Run the retrospective frozen-policy check in drift-design.md. Uses audit_n07b.py's raw reader."""
import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
import time

import numpy as np
from scipy.linalg import eigh, LinAlgError

from audit_n07b import COUPLINGS, SEEDS, SHORT, TRI, jk_error, read_chain


def masses(corr, v):
    n = len(corr)
    projected = np.einsum("si,stij,sj->st", v, corr, v)
    energy = np.full((n, 2), np.nan)
    valid = (projected[:, :-1] > 0) & (projected[:, 1:] > 0)
    ratios = np.divide(projected[:, :-1], projected[:, 1:], where=valid)
    np.log(ratios, where=valid, out=energy)
    return energy


def refit(groups, vacuum, sizes, zero, retained):
    """Return an adaptable estimate and the unmodified variational estimate for the full subset."""
    g = groups[retained]
    v = vacuum[retained]
    count = sizes[retained]
    total = count.sum()
    norms = np.r_[total, total - count]
    numer = np.concatenate([g.sum(axis=0, keepdims=True), g.sum(axis=0) - g])
    data = numer / norms[:, None, None, None]
    vmean = np.vstack([v.sum(axis=0), v.sum(axis=0) - v]) / norms[:, None]
    data[:, zero] -= (vmean[:, TRI[0]] * vmean[:, TRI[1]])[:, :, None]
    n_classes = data.shape[1]
    sampled = np.full((len(norms), n_classes, 2), np.nan)
    direct = np.full((n_classes, 2), np.nan)
    most_smeared = np.full((n_classes, 2), np.nan)
    one_level = np.zeros(n_classes, dtype=bool)
    normalized_resids = []
    basis = np.zeros((len(norms), 4))
    basis[:, -1] = 1
    for row in range(n_classes):
        corr = np.empty((len(norms), 3, 4, 4))
        corr[:, :, TRI[0], TRI[1]] = data[:, row].transpose(0, 2, 1)
        corr[:, :, TRI[1], TRI[0]] = data[:, row].transpose(0, 2, 1)
        vecs = []
        full = None
        for i, mat in enumerate(corr):
            try:
                val, vec = eigh(mat[1], mat[0], driver="gvd", check_finite=False)
            except LinAlgError:
                vecs.append(None)
                continue
            principal = vec[:, -1]
            if i == 0:
                full = principal
            vecs.append(principal)
        if full is not None:
            direct[row] = masses(corr[:1], full[None, :])[0]
        smeared = masses(corr, basis)
        most_smeared[row] = smeared[0]
        if any(x is None for x in vecs):
            one_level[row] = True
            sampled[:, row] = smeared
        else:
            sampled[:, row] = masses(corr, np.stack(vecs))
    finite = np.isfinite(sampled).all(axis=0)
    errors = jk_error(sampled[1:])
    use1 = finite[:, 1] & (errors[:, 1] <= .1)
    category = np.where(use1, 1, np.where(finite[:, 0], 0, -1))
    flags = np.where(~finite[:, 1], "unavailable", np.where(errors[:, 1] > .1, "threshold", "use_E1"))
    return dict(category=category, flags=flags, sampled=sampled[0], one_level=one_level,
                full_variational=direct, full_one_level=most_smeared, retained_measurements=int(total))


def weights_at_policy(fit, base, weights):
    idx = np.arange(len(weights))
    energy = np.where(base["one_level"][:, None], fit["full_one_level"], fit["full_variational"])
    t = base["category"]
    with np.errstate(invalid="ignore"):
        contrib = weights * np.exp(-SHORT * energy[idx, np.maximum(0, t)])
    contrib[t == -1] = 0.0
    return contrib


def analyze(raw, beta, hashes, baseline_receipt):
    chains = []
    labels = []
    for mode, seeds in zip(("laptop","desktop"), SEEDS[beta]):
        for seed in seeds:
            rel = f"{mode}/d-24x16-{beta}-{seed}-disp.tsv"
            chains.append(read_chain(raw, rel, beta, seed, hashes[rel]))
            labels.append(str(seed))
    keys = chains[0][0]
    assert all(c[0]==keys for c in chains)
    groups = np.concatenate([c[1] for c in chains])[:, :, :, :3]
    vacuum = np.concatenate([c[2] for c in chains])
    sizes = np.concatenate([c[3] for c in chains])
    weights = np.array([mult * (3 if ch=="P" else 1) for ch, _, _, mult in keys])
    zero = next(i for i,k in enumerate(keys) if k[0]=="G" and k[2]==(0,0,0))
    idx = np.arange(len(groups))
    base = refit(groups, vacuum, sizes, zero, idx)
    nominal = weights_at_policy(base, base, weights)
    assert np.isfinite(nominal).all()
    full = float(nominal.sum())
    assert math.isclose(full, baseline_receipt["primary"], rel_tol=1e-10)
    subsets = {"first":idx[idx%4 < 2], "second":idx[idx%4 >= 2]}
    subsets.update({f"omit_{k}":idx[idx//4!=j] for j,k in enumerate(labels)})
    contributions = {}
    results = {}
    sums = {}
    for key, selected in subsets.items():
        run = refit(groups, vacuum, sizes, zero, selected)
        values = weights_at_policy(run, base, weights)
        contributions[key] = values
        good = np.isfinite(values)
        estimate = float(values.sum()) if good.all() else None
        delta = estimate-full if estimate is not None else None
        reason_pairs = {}
        for old,new in zip(base["flags"],run["flags"]):
            name=f"{old} -> {new}"
            reason_pairs[name]=1+reason_pairs.get(name,0)
        bad = [{"channel":keys[j][0], "id":keys[j][1], "momentum":keys[j][2],
                "baseline_contribution":float(nominal[j])} for j in np.flatnonzero(~good)]
        results[key] = dict(frozen_sum=estimate, delta_from_full=delta,
            relative_to_full_percent=100*delta/full if delta is not None else None,
            groups=len(selected), samples=run["retained_measurements"],
            undefined_classes=bad, missing_baseline_weight=float(nominal[~good].sum()),
            evaluable_partial_sum=float(values[good].sum()),
            comparable_full_partial_sum=float(nominal[good].sum()),
            category_changes=int((base["category"]!=run["category"]).sum()),
            changed_one_level_policy=int((base["one_level"]!=run["one_level"]).sum()),
            policy_reason_counts=reason_pairs)
        print(beta,key,estimate,"skipped",len(bad),"changes",results[key]["category_changes"],flush=True)
    a,b=contributions["first"],contributions["second"]
    same=np.isfinite(a)&np.isfinite(b)
    diff=float(b[same].sum()-a[same].sum())
    return dict(primary=full, comparisons=results, half_difference=dict(
        defined=bool(same.all()), second_minus_first_on_shared_classes=diff,
        percent_of_full_sum_on_shared_classes=100*diff/float(nominal[same].sum()),
        baseline_weight_outside_shared_classes=float(nominal[~same].sum()),
        combined_classes_evaluable=int(same.sum()), shared_first=float(a[same].sum()),
        shared_second=float(b[same].sum())))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("raw","evidence","output"):p.add_argument(k,type=Path)
    args=p.parse_args()
    start=time.monotonic()
    hashes={path:sha for sha,path in (line.split() for line in (args.evidence/"STREAMS.sha256").read_text().splitlines())}
    prior=json.loads((args.output/"combined-audit.json").read_text())["results"]
    results={beta:analyze(args.raw,beta,hashes,prior[beta]) for beta in COUPLINGS}
    receipt=dict(results=results, runtime_seconds=time.monotonic()-start,
        design_sha256=hashlib.sha256(Path(__file__).with_name("drift-design.md").read_bytes()).hexdigest(),
        code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (args.output/"drift-audit.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
