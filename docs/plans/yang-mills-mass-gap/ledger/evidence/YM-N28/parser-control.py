#!/usr/bin/env python3
"""N28 synthetic parser, group-statistics and seal controls."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np

import reduce as base

L, T = 12, 24
STEP = T//2 + 1
BIN = 100
SYNTHETIC_SEEDS = (9900000001, 9900000002)


def fixture_classes():
    entries = {}
    lines = []
    for kind, dimensions in (("G", 3), ("P", 2)):
        for cid, (key, mult) in enumerate(sorted(base.orbit_counts(L, dimensions).items())):
            coordinates = " ".join(map(str, key))
            lines.append(f"# {kind} {cid} {coordinates} {mult}\n")
            entries[kind, cid] = (key, mult*(3 if kind == "P" else 1))
    lines.append("# E 0 2\n")
    entries["E", 0] = ((), 2)
    return dict(sorted(entries.items())), lines


def feature_offsets(reference):
    return np.asarray(
        [ix + p*STEP + t for ix in range(len(reference))
         for p in range(len(base.PAIRS)) for t in range(base.TIMES)]
        + [500+i for i in range(4)], dtype=float,
    )


def text_field(value):
    # A mean with denominator 1000 gives a 100-measurement sum
    # with denominator 10, represented exactly as a decimal string.
    return f"{value/10:.1f}"


def synthetic_stream(nbins, intercept, seed, reference, header):
    lines = [
        f"# dispersion_scan L={L} T={T} beta=2.3235 therm=2000 meas={nbins*BIN}"
        f" every=5 seed={seed} bin={BIN} tmax={T//2} levels=0,4,8,16\n",
        *header,
    ]
    for index in range(nbins):
        for ix, (kind, cid) in enumerate(reference):
            values = [text_field(intercept+index+ix+p*STEP+t)
                      for p in range(len(base.PAIRS)) for t in range(STEP)]
            lines.append(f"{kind}\t{index}\t{cid}\t{BIN}\t" + "\t".join(values) + "\n")
        gb = [text_field(intercept+index+500+i) for i in range(4)]
        lines.append(f"GB\t{index}\t0\t{BIN}\t" + "\t".join(gb) + "\n")
    return lines


def write_entry(scratch, name, lines, seed, bins):
    path = scratch / (name + ".tsv")
    with path.open("w", encoding="ascii", newline="") as file:
        file.writelines(lines)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    return {"path": str(path), "seed": seed, "sha256": digest, "bins": bins}


def close(actual, expected, what):
    base.require(np.allclose(actual, expected, rtol=0, atol=1e-13),
                 what + " differs from the analytic fixture")


def mutate_row(line, field, replacement):
    parts = line.rstrip("\n").split("\t")
    parts[field] = replacement
    return "\t".join(parts) + "\n"


def main(scratch):
    scratch.mkdir(parents=True, exist_ok=True)
    reference, header = fixture_classes()
    offsets = feature_offsets(reference)
    point = {"point": "SYNTHETIC_PARSER", "L": L, "T": T, "beta": "2.3235"}
    stream_data = []
    reports = []
    expected_means, expected_vars, observed_means, observed_vars = [], [], [], []
    for nbins, intercept, seed, B in (
        (10, 10, SYNTHETIC_SEEDS[0], 4),
        (17, 20, SYNTHETIC_SEEDS[1], 8),
    ):
        lines = synthetic_stream(nbins, intercept, seed, reference, header)
        entry = write_entry(scratch, str(seed), lines, seed, nbins)
        stream_data.append((entry, lines))
        seen, mean, var, retained, report = base.stream_statistics(point, entry)
        N = nbins//B*B
        base.require(seen == reference, "class schema mismatch")
        base.require(retained == N*BIN and report["retained_bins"] == N, "incorrect trailing trim")
        base.require(report["groups"][str(B)] == N//B, "incorrect largest group count")
        analytic_mean = (intercept + offsets + FractionLikeHalf(N-1))/1000
        analytic_var = B*B*(N//B+1)/(12*10**6)
        close(mean, analytic_mean, "stream mean")
        close(var, analytic_var, "stream variance")
        base.require(report["maximum_variance_choice_count"][str(B)] == len(offsets),
                     "largest group variance did not win")
        expected_means.append(analytic_mean)
        expected_vars.append(np.full(len(offsets), analytic_var))
        observed_means.append(mean)
        observed_vars.append(var)
        reports.append({
            "seed": seed, "digest": entry["sha256"], "complete_bins": nbins,
            "retained_bins": N, "largest_B": B,
            "statistics_checked": len(offsets),
            "max_mean_error": float(np.max(np.abs(mean-analytic_mean))),
            "max_variance_error": float(np.max(np.abs(var-analytic_var))),
        })
    w = np.asarray([1/3, 2/3])
    predicted = np.stack(expected_means)
    observed = np.stack(observed_means)
    pooled_expected = np.sum(predicted*w[:,None], axis=0)
    pooled_observed = np.sum(observed*w[:,None], axis=0)
    within_expected = w[0]**2*expected_vars[0] + w[1]**2*expected_vars[1]
    within_observed = np.sum(w[:,None]**2*np.stack(observed_vars), axis=0)
    between_expected = 2*(w[0]**2*(predicted[0]-pooled_expected)**2 +
                          w[1]**2*(predicted[1]-pooled_expected)**2)
    between_observed = 2*np.sum(w[:,None]**2*(observed-pooled_observed)**2, axis=0)
    se_expected = np.sqrt(np.maximum(within_expected, between_expected))
    se_observed = np.sqrt(np.maximum(within_observed, between_observed))
    close(pooled_observed, pooled_expected, "pooled mean")
    close(within_observed, within_expected, "within variance")
    close(between_observed, between_expected, "between variance")
    close(se_observed, se_expected, "empirical standard error")

    point["streams"] = [entry for entry, _ in stream_data]
    complete_result = base.reduce(point)
    base.require(complete_result["status"] == "COMPLETED_CONDITIONAL_REDUCTION" and
                 complete_result["retained_measurements"] == 2400,
                 "full reader did not complete synthetic integrity path")

    entry, original = stream_data[0]
    nbins, seed = entry["bins"], entry["seed"]
    first = len(header)+1
    # The prefix is complete even though a production time limit may
    # have left far fewer bins than requested in the original header.
    early_stop = original[:]
    early_stop[0] = early_stop[0].replace("meas=1000", "meas=2000")
    short = write_entry(scratch, "early-stop-complete", early_stop, seed, nbins)
    _, _, _, retained, _ = base.stream_statistics(point, short)
    base.require(retained == 800, "complete sealed early stop was rejected")

    duplicate = original[:first] + [original[first]] + original[first:]
    missing = original[:first] + original[first+1:]
    wrong_orbit = original[:]
    words = wrong_orbit[1].split()
    words[-1] = str(int(words[-1])+1)
    wrong_orbit[1] = " ".join(words)+"\n"
    unequal = original[:]
    unequal[first] = mutate_row(unequal[first], 3, "99")
    nonfinite = original[:]
    nonfinite[first] = mutate_row(nonfinite[first], 4+T//2, "nan")
    wrong_index = original[:]
    wrong_index[first] = mutate_row(wrong_index[first], 1, "1")
    partial_bin = original[:] + [mutate_row(original[first], 1, str(nbins))]
    truncated_row = original[:] + [f"G\t{nbins}\t0\t100\t1.0"]
    corrupt = [
        ("seal", original+["\n"], "seal hash mismatch"),
        ("duplicate", duplicate, "unknown or duplicate class"),
        ("missing", missing, "missing class"),
        ("orbit", wrong_orbit, "incorrect header orbit multiplicity"),
        ("unequal", unequal, "unequal or nonregistered"),
        ("nonfinite-unused-delay", nonfinite, "nonfinite correlator"),
        ("wrong-index", wrong_index, "unexpected bin index"),
        ("partial-bin", partial_bin, "partial bin in sealed input"),
        ("truncated-row", truncated_row, "wrong correlator row width"),
    ]
    failures = {}
    for name, lines, expected_message in corrupt:
        bad_entry = write_entry(scratch, name, lines, seed, nbins)
        if name == "seal":
            bad_entry["sha256"] = entry["sha256"]
        try:
            base.stream_statistics(point, bad_entry)
        except ValueError as error:
            base.require(expected_message in str(error),
                         "wrong integrity failure for " + name + ": " + str(error))
            failures[name] = str(error)
        else:
            raise ValueError("malformed stream accepted: " + name)
    return {
        "status": "PASS", "streams": reports, "verified_statistics": len(offsets),
        "pooled_mean_max_error": float(np.max(np.abs(pooled_observed-pooled_expected))),
        "within_max_error": float(np.max(np.abs(within_observed-within_expected))),
        "between_max_error": float(np.max(np.abs(between_observed-between_expected))),
        "se_max_error": float(np.max(np.abs(se_observed-se_expected))),
        "full_reader_status": complete_result["status"],
        "early_stop_complete_retained": retained,
        "integrity_failures": failures,
    }


def FractionLikeHalf(integer):
    # Dividing an integer by two is exact in binary for these small fixtures.
    return integer/2


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", type=Path, required=True)
    args = parser.parse_args()
    json.dump(main(args.scratch), sys.stdout, indent=2, allow_nan=False)
    print()
