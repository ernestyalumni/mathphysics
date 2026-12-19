#!/usr/bin/env python3
"""N28b secondary reader, using N28's frozen stream and interval routines."""
import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "YM-N28"))
import reduce as base  # noqa: E402

MAX_STAGES = 10


def improved_nuisance(label, H):
    if label == ("G", 0):
        return 4 * (H + H*H)
    return 4*H if label[0] == "E" else H


def adaptive_comparison(sum_num, sum_sq_num, n, d_denom, gstar):
    result = base.comparison(sum_num, sum_sq_num, n, d_denom, gstar)
    result["g_at_least"] = Fraction(sum_num, base.GRID**n) >= gstar
    result["excludes"] = result["g_at_least"] or result["ratio_exceeds"]
    return result


def iterative(reference, forms, T, k, d_denom, gstar):
    """One secondary point/d/k. Each class has a fixed distinct-state count."""
    labels = list(reference)
    n = T // 4
    denom = base.GRID**n
    q = gstar
    best = {label: 0 for label in labels}
    choices = dict.fromkeys(labels)
    stages = []

    for stage_index in range(1, MAX_STAGES + 1):
        H = q**3 * gstar
        counts = Counter()
        incompatible = []
        changed = 0
        updates = []
        for label in labels:
            kind, cid = label
            delta = improved_nuisance(label, H)
            previous = best[label]
            for numer, vec in forms[label]:
                for t in range(base.TIMES - 1):
                    x, ratio, status = base.ratio_test(vec, T, t, delta)
                    counts[status] += 1
                    if status == "INCOMPATIBLE":
                        incompatible.append({
                            "channel": kind, "class": cid, "vector": numer,
                            "t": t, "ratio": base.exact_string(ratio),
                        })
                    if x > best[label]:
                        best[label] = x
                        choices[label] = {
                            "vector": numer, "t": t, "stage": stage_index,
                            "ratio": base.exact_string(ratio),
                            "next_low": base.exact_string(vec[t+1].low),
                            "prev_high": base.exact_string(vec[t].high),
                        }
            if best[label] > previous:
                changed += 1
                updates.append({"channel": kind, "class": cid,
                                "from": previous, "to": best[label]})
        y_num = {label: best[label]**n for label in labels}
        sum_num = sum(reference[label][1] * y_num[label] for label in labels)
        sum_sq_num = sum(reference[label][1] * y_num[label]**2 for label in labels)
        maximum = max(y_num.values(), default=0)
        result = adaptive_comparison(sum_num, sum_sq_num, n, d_denom, gstar)
        record = {
            "stage": stage_index, "q": base.exact_string(q),
            "q_float": float(q), "H": base.exact_string(H), "H_float": float(H),
            "maximum_y": base.exact_string(Fraction(maximum, denom)),
            "counts": dict(counts), "incompatible": incompatible,
            "changed_classes": changed, "updates": updates, **result,
        }
        stages.append(record)
        if k == 6 and incompatible:
            stop = "PRIMARY_INTERVAL_INCOMPATIBILITY"
            status = "UNRESOLVED_INTERVAL_INCOMPATIBILITY"
            break
        if result["excludes"]:
            stop = status = "CONDITIONAL_EXCLUSION"
            break
        next_q = gstar - Fraction(sum_num - maximum, denom)
        base.require(0 < next_q <= q, "adaptive q did not stay positive and nonincreasing")
        record["next_q"] = base.exact_string(next_q)
        if next_q == q:
            stop = "STABLE_Q"
            status = "NO_EXCLUSION"
            break
        q = next_q
    else:
        stop = "TEN_STAGE_CAP"
        status = "NO_EXCLUSION"

    final_classes = []
    contribution = Counter()
    for label, (key, mult) in reference.items():
        contribution[label[0]] += mult * y_num[label]
        final_classes.append({
            "channel": label[0], "class": label[1], "key": key,
            "multiplicity": mult, "x_grid": best[label],
            "weight": float(Fraction(y_num[label], denom)),
            "total_weight": float(Fraction(mult*y_num[label], denom)),
            "choice": choices[label],
        })
    return {
        "k": k, "d_denom": d_denom, "status": status, "stop": stop,
        "stage_count": len(stages), "stages": stages, "final_classes": final_classes,
        "sum_y": stages[-1]["sum_y"], "sum_y2": stages[-1]["sum_y2"],
        "g_at_least": stages[-1]["g_at_least"],
        "ratio_exceeds": stages[-1]["ratio_exceeds"],
        "channel_weights": {
            kind: base.exact_string(Fraction(contribution[kind], denom))
            for kind in ("G", "P", "E")
        },
    }


def reduce(point):
    """Repeat the frozen N28 grouping and direction recipe, then iterate."""
    L, T = point["L"], point["T"]
    entries = point["streams"]
    base.require(len(entries) >= 2, "at least two manifest streams required")
    base.require(len({e["seed"] for e in entries}) == len(entries), "duplicate stream seeds")
    base.require(len({e["sha256"].lower() for e in entries}) == len(entries), "duplicate seals")
    reference = None
    reports = []
    streams = []
    for entry in entries:
        classes, mean, var, retained, report = base.stream_statistics(point, entry)
        base.require(reference is None or reference == classes, "class schemas differ")
        reference = classes
        reports.append(report)
        if retained:
            streams.append((mean, var, retained))
    output = {"point": point["point"], "L": L, "T": T, "beta": point["beta"],
              "streams": reports}
    if len(streams) != len(entries):
        output.update(status="UNRESOLVED_STREAM_INTEGRITY", tests=[])
        return output
    weights = np.asarray([s[2] for s in streams], dtype=float)
    weights /= np.sum(weights)
    means = np.stack([s[0] for s in streams])
    variances = np.stack([s[1] for s in streams])
    pooled = np.sum(weights[:, None] * means, axis=0)
    within = np.sum(weights[:, None]**2 * variances, axis=0)
    between = len(streams)/(len(streams)-1) * np.sum(
        weights[:, None]**2 * (means - pooled)**2, axis=0
    )
    se = np.sqrt(np.maximum(within, between))

    width = len(base.PAIRS) * base.TIMES
    directions = {}
    output["directions"] = []
    for ix, label in enumerate(reference):
        channel, cid = label
        gb = pooled[-4:] if label == ("G", 0) else None
        vec, report = base.gevp_direction(pooled[ix*width:(ix+1)*width], gb)
        directions[label] = list(base.UNITS) + ([] if vec is None else [vec])
        output["directions"].append({"channel": channel, "class": cid, **report})

    tests = []
    for k in base.ENVELOPES:
        intervals = base.padded_intervals(pooled, se, k)
        forms = {}
        for ix, label in enumerate(reference):
            values = intervals[ix*width:(ix+1)*width]
            gb = intervals[-4:] if label == ("G", 0) else None
            forms[label] = [(num, base.vector_correlators(values, num, gb))
                            for num in directions[label]]
        for d_denom, gstar in base.SEED_BOUNDS:
            tests.append(iterative(reference, forms, T, k, d_denom, gstar))
    output.update(status="COMPLETED_CONDITIONAL_REDUCTION", tests=tests)
    return output


def exact_correlators(x, Z, T):
    values = [(x**t + x**(T-t))/Z for t in range(base.TIMES)]
    return [base.Interval(value, value) for value in values]


def controls():
    original = base.controls()
    d_denom, gstar = base.SEED_BOUNDS[0]
    n, T = 6, 24
    x_values = [Fraction(2, 5), Fraction(2, 5), Fraction(3, 10)]
    Z = 1 + sum(x**T for x in x_values)
    true_weights = [x**n for x in x_values]
    true_g = sum(true_weights)
    true_g2 = sum(y*y for y in true_weights)
    base.require((1+true_g)**2/(1+true_g2) <= 1+Fraction(1, d_denom), "illegal seed fixture")
    # The three labels here are abstract independent sectors of the fixture,
    # not a lattice orbit count. Their transfer spectrum is given explicitly.
    labels = [("P", 0), ("P", 1), ("G", 1)]
    reference = {label: ((), 1) for label in labels}
    forms = {label: [(base.UNITS[0], exact_correlators(x, Z, T))]
             for label, x in zip(labels, x_values)}
    outcome = iterative(reference, forms, T, 6, d_denom, gstar)
    base.require(outcome["status"] == "NO_EXCLUSION", "legal seed was excluded")
    max_true = max(true_weights)
    previous = Fraction(0)
    previous_q = gstar
    current_grid = dict.fromkeys(labels, 0)
    null_obs = 2 * x_values[0]**T / Z
    null_form = [base.Interval(null_obs, null_obs)] * base.TIMES
    true_thermal_weight = Z - 1
    for stage in outcome["stages"]:
        S = Fraction(stage["sum_y"])
        q = Fraction(stage["q"])
        H = Fraction(stage["H"])
        base.require(previous <= S < gstar, "adaptive sum not monotone or exceeds true bound")
        base.require(max_true <= q <= previous_q, "adaptive q violated the fixture")
        base.require(H >= true_thermal_weight, "adaptive thermal bound violated fixture")
        base.require(all(base.ratio_test(null_form, T, t, H)[0] == 0
                         for t in range(base.TIMES - 1)), "false null signal")
        for update in stage["updates"]:
            label = update["channel"], update["class"]
            base.require(current_grid[label] == update["from"], "update chain mismatch")
            base.require(update["to"] >= update["from"], "weight decreased")
            current_grid[label] = update["to"]
        for label, x in zip(labels, x_values):
            base.require(Fraction(current_grid[label], base.GRID) <= x, "overcertified state")
        previous, previous_q = S, q
    base.require(len(outcome["stages"]) > 1 and previous_q < gstar,
                 "legal seed did not tighten its q bound")
    base.require(Fraction(outcome["sum_y"]) <= true_g, "overcertified total weight")

    # Reapply the two original fixtures to the iterative driver as well.
    x = Fraction(1, 2)
    single_reference = {("P", 0): ((), 1)}
    single_forms = {("P", 0): [(base.UNITS[0], exact_correlators(x, 1+x**T, T))]}
    two_level = iterative(single_reference, single_forms, T, 6, d_denom, gstar)
    base.require(two_level["status"] == "CONDITIONAL_EXCLUSION", "lost two-level control")
    a, b = Fraction(1, 4), Fraction(1, 8)
    null_values = [(a**(T-t)*b**t+b**(T-t)*a**t)/(1+a**T+b**T)
                   for t in range(base.TIMES)]
    null_forms = {("P", 0): [(base.UNITS[0], [base.Interval(v, v) for v in null_values])]}
    null = iterative(single_reference, null_forms, T, 6, d_denom, gstar)
    base.require(Fraction(null["sum_y"]) == 0 and null["status"] == "NO_EXCLUSION",
                 "lost excited-only null control")
    equal_num = gstar * base.GRID**n
    base.require(equal_num.denominator == 1, "fixture equality not on weight denominator")
    equal = adaptive_comparison(int(equal_num), int(equal_num)**2, n, d_denom, gstar)
    base.require(equal["g_at_least"] and not equal["g_exceeds"], "strict seed equality failed")
    return {
        "status": "PASS", "original_controls": original,
        "legal_true_g": base.exact_string(true_g), "legal_true_x_max": base.exact_string(max_true),
        "legal": outcome, "two_level_iterative": two_level["status"],
        "null_iterative": null["status"], "strict_equality_control": equal["g_at_least"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--controls", action="store_true")
    parser.add_argument("--manifest", type=Path)
    args = parser.parse_args()
    base.require(args.controls != bool(args.manifest), "choose controls or sealed manifest")
    result = controls() if args.controls else reduce(json.loads(args.manifest.read_text()))
    json.dump(result, sys.stdout, indent=2, allow_nan=False)
    print()


if __name__ == "__main__":
    main()
