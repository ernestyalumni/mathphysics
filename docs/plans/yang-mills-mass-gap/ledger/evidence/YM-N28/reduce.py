#!/usr/bin/env python3
"""N28 producer: archived-data statistics and exact conditional spectral test.

Input manifest fields are documented in reducer.md. Raw amplitudes are read only
by reduce; controls uses synthetic rational transfer matrices and orbit counts.
"""
import argparse
from collections import Counter
from decimal import Decimal
from fractions import Fraction
import hashlib
import itertools
import json
import math
from pathlib import Path
import sys

import numpy as np

PAIRS = tuple((i, j) for i in range(4) for j in range(i, 4))
TIMES = 5
BIN_SIZES = (1, 2, 4, 8, 16)
ENVELOPES = (0, 3, 6, 10)
SEED_BOUNDS = ((45, Fraction(113, 10000)), (80, Fraction(63, 10000)))
GRID = 10**8
SCALE = 10**14
UNITS = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def orbit_counts(L, dims):
    return Counter(
        tuple(sorted(min(x, L - x) for x in momentum))
        for momentum in itertools.product(range(L), repeat=dims)
    )


def initial_header(raw):
    fields = raw.decode("ascii").strip().split()
    require(fields[:2] == ["#", "dispersion_scan"], "bad stream signature")
    metadata = {}
    for field in fields[2:]:
        key, value = field.split("=", 1)
        require(key not in metadata, "duplicate metadata " + key)
        metadata[key] = value
    require(
        set(metadata) == {
            "L", "T", "beta", "therm", "meas", "every", "seed", "bin",
            "tmax", "levels",
        },
        "unexpected metadata fields",
    )
    return metadata


def validate_header(metadata, point, entry):
    L, T = int(metadata["L"]), int(metadata["T"])
    require(L == point["L"] and T == point["T"], "geometry mismatch")
    require(T == 2 * L and T % 4 == 0, "N28 needs T=4n and L=2n")
    require(Decimal(metadata["beta"]) == Decimal(str(point["beta"])), "beta mismatch")
    require(int(metadata["seed"]) == entry["seed"], "seed mismatch")
    require(int(metadata["tmax"]) == T // 2, "tmax mismatch")
    require(metadata["levels"] == "0,4,8,16", "smearing levels mismatch")
    require(int(metadata["therm"]) == 2000, "thermalization mismatch")
    require(int(metadata["every"]) == 5, "sampling stride mismatch")
    require(int(metadata["bin"]) == 100, "registered bin size mismatch")
    require(int(metadata["meas"]) > 0, "invalid requested measurement count")
    for key, value in entry.get("header", {}).items():
        require(metadata.get(key) == str(value), "sealed header mismatch " + key)


def parse_classes(header, L):
    classes = {}
    for fields in header:
        require(fields[0] == "#" and len(fields) >= 4, "bad class header")
        kind, index = fields[1], int(fields[2])
        require(kind in ("G", "P", "E"), "unexpected channel " + kind)
        dim = {"G": 3, "P": 2, "E": 0}[kind]
        require(len(fields) == 4 + dim, "bad class width")
        key = tuple(map(int, fields[3:-1]))
        mult = int(fields[-1])
        require((kind, index) not in classes, "duplicate class id")
        classes[kind, index] = (key, mult)
    for kind, dim in (("G", 3), ("P", 2)):
        group = {index: value for (k, index), value in classes.items() if k == kind}
        require(set(group) == set(range(len(group))), "nonconsecutive class IDs")
        actual = Counter(key for key, mult in group.values())
        expected = orbit_counts(L, dim)
        require(actual == Counter(expected.keys()), "incomplete or duplicate orbit list")
        require(
            all(expected[key] == mult for key, mult in group.values()),
            "incorrect header orbit multiplicity",
        )
    require(
        {index: value for (k, index), value in classes.items() if k == "E"}
        == {0: ((), 2)},
        "missing or malformed E class",
    )
    require(classes["G", 0] == ((0, 0, 0), 1), "G0 not rest scalar")
    return {
        label: (key, mult * (3 if label[0] == "P" else 1))
        for label, (key, mult) in sorted(classes.items())
    }


def file_scan(point, entry):
    """First pass: hash exact bytes and count GB markers; full checks on pass 2."""
    source = Path(entry["path"])
    digest = hashlib.sha256()
    header = []
    count = 0
    rows_started = False
    with source.open("rb") as f:
        first = f.readline()
        digest.update(first)
        metadata = initial_header(first)
        validate_header(metadata, point, entry)
        for raw in f:
            digest.update(raw)
            if raw.startswith(b"#"):
                require(not rows_started, "header in middle of stream")
                header.append(raw.decode("ascii").strip().split())
            else:
                rows_started = True
                if raw.startswith(b"GB\t"):
                    count += 1
    actual = digest.hexdigest()
    require(actual == entry["sha256"].lower(), "seal hash mismatch")
    require(count <= int(metadata["meas"]) // int(metadata["bin"]), "too many bins")
    if "bins" in entry:
        require(count == entry["bins"], "sealed bin count mismatch")
    return metadata, parse_classes(header, point["L"]), count, actual


class GroupStats:
    """Welford accumulation on disjoint group means, one array per size."""

    def __init__(self, size, width):
        self.size = size
        self.total = np.zeros(width)
        self.mean = np.zeros(width)
        self.m2 = np.zeros(width)
        self.pending = 0
        self.groups = 0

    def add(self, values):
        self.total += values
        self.pending += 1
        if self.pending == self.size:
            self.groups += 1
            group_mean = self.total / self.size
            delta = group_mean - self.mean
            self.mean += delta / self.groups
            self.m2 += delta * (group_mean - self.mean)
            self.total.fill(0)
            self.pending = 0

    def variance_of_mean(self):
        require(self.groups >= 2 and self.pending == 0, "malformed group count")
        return np.maximum(self.m2, 0) / ((self.groups - 1) * self.groups)


def stream_statistics(point, entry):
    metadata, classes, count, digest = file_scan(point, entry)
    sizes = [size for size in BIN_SIZES if count >= 2 * size]
    retain = count // sizes[-1] * sizes[-1] if sizes else 0
    if count < 8:
        retain = 0
        sizes = []
    labels = list(classes)
    width = len(labels) * len(PAIRS) * TIMES + 4
    offsets = {label: i * len(PAIRS) * TIMES for i, label in enumerate(labels)}
    step = int(metadata["tmax"]) + 1
    selected = [p * step + t for p in range(len(PAIRS)) for t in range(TIMES)]
    measurements = int(metadata["bin"])
    stats = [GroupStats(size, width) for size in sizes]
    data = np.zeros(width)
    seen = set()
    bins_processed = 0
    second_digest = hashlib.sha256()
    observed_header = []
    with Path(entry["path"]).open("rb") as f:
        for lineno, raw in enumerate(f, 1):
            second_digest.update(raw)
            if raw.startswith(b"#"):
                observed_header.append(raw.decode("ascii").strip().split())
                continue
            fields = raw.decode("ascii").strip().split("\t")
            require(len(fields) >= 4, "truncated record at line " + str(lineno))
            kind, index, class_id, n = fields[0], *map(int, fields[1:4])
            require(index == bins_processed, "unexpected bin index at line " + str(lineno))
            require(n == measurements, "unequal or nonregistered per-bin measurement count")
            values = tuple(map(float, fields[4:]))
            require(all(map(math.isfinite, values)), "nonfinite correlator")
            if kind == "GB":
                require(class_id == 0 and len(values) == 4, "bad GB row")
                require(seen == set(labels), "missing class(s) in bin " + str(index))
                data[-4:] = np.asarray(values) / n
                if index < retain:
                    for stat in stats:
                        stat.add(data)
                seen.clear()
                bins_processed += 1
            else:
                label = (kind, class_id)
                require(label in offsets and label not in seen, "unknown or duplicate class")
                require(len(values) == len(PAIRS) * step, "wrong correlator row width")
                seen.add(label)
                offset = offsets[label]
                end = offset + len(PAIRS) * TIMES
                data[offset:end] = np.asarray([values[item] for item in selected]) / n
    require(not seen, "partial bin in sealed input")
    require(bins_processed == count, "complete bin count mismatch")
    require(second_digest.hexdigest() == digest, "input changed between passes")
    require(parse_classes(observed_header[1:], point["L"]) == classes, "header changed")

    report = {
        "seed": entry["seed"], "sha256": digest, "header": metadata,
        "complete_bins": count, "retained_bins": retain, "trailing_bins": count - retain,
        "groups": {str(stat.size): stat.groups for stat in stats},
    }
    if not stats:
        report["gate"] = "FEWER_THAN_EIGHT_COMPLETE_BINS"
        return classes, None, None, 0, report
    variances = np.stack([stat.variance_of_mean() for stat in stats])
    max_var = np.max(variances, axis=0)
    winners = np.argmax(variances[::-1], axis=0)
    report["maximum_variance_choice_count"] = {
        str(size): int(np.count_nonzero(winners == i))
        for i, size in enumerate(reversed(sizes))
    }
    nonzero = max_var > 0
    report["largest_group_variance_fraction"] = {
        "nonzero_statistics": int(np.count_nonzero(nonzero)),
        "median": float(np.median(variances[-1, nonzero] / max_var[nonzero]))
        if np.any(nonzero) else None,
        "minimum": float(np.min(variances[-1, nonzero] / max_var[nonzero]))
        if np.any(nonzero) else None,
    }
    report["gate"] = "PASS"
    return classes, stats[0].mean, max_var, retain * measurements, report


class Interval:
    """Closed rational interval, exact operations for selected quadratic forms."""

    def __init__(self, low, high):
        self.low = Fraction(low)
        self.high = Fraction(high)
        require(self.low <= self.high, "reversed rational interval")

    def __add__(self, other):
        return Interval(self.low + other.low, self.high + other.high)

    def __sub__(self, other):
        return Interval(self.low - other.high, self.high - other.low)

    def scale(self, scalar):
        a, b = scalar * self.low, scalar * self.high
        return Interval(min(a, b), max(a, b))

    def square(self):
        a, b = self.low**2, self.high**2
        return Interval(0 if self.low <= 0 <= self.high else min(a, b), max(a, b))


def padded_intervals(mean, se, k):
    return [
        Interval(
            Fraction(math.floor((a - k * b) * SCALE) - 1, SCALE),
            Fraction(math.ceil((a + k * b) * SCALE) + 1, SCALE),
        )
        for a, b in zip(mean, se)
    ]


def center_matrix(values, time, gb):
    mat = np.zeros((4, 4))
    for pair, (i, j) in enumerate(PAIRS):
        mat[i, j] = mat[j, i] = values[pair * TIMES + time]
    return mat if gb is None else mat - np.outer(gb, gb)


def gevp_direction(values, gb):
    c0 = center_matrix(values, 0, gb)
    c1 = center_matrix(values, 1, gb)
    try:
        chol = np.linalg.cholesky(c0)
        left = np.linalg.solve(chol, c1)
        whitened = np.linalg.solve(chol, left.T).T
        eigenvalue, vectors = np.linalg.eigh((whitened + whitened.T) / 2)
        coeff = np.linalg.solve(chol.T, vectors[:, -1])
        coeff = coeff / np.sum(np.abs(coeff))
        if coeff[np.argmax(np.abs(coeff))] < 0:
            coeff = -coeff
        numer = tuple(int(round(float(x) * 10**9)) for x in coeff)
        require(sum(map(abs, numer)) != 0, "zero rounded GEVP vector")
    except (np.linalg.LinAlgError, ValueError, OverflowError) as error:
        return None, {"status": "OMITTED", "reason": str(error)}
    return numer, {
        "status": "USED", "vector": numer,
        "largest_eigenvalue": float(eigenvalue[-1]),
    }


def vector_correlators(intervals, numer, gb):
    normalizer = sum(map(abs, numer))
    v = [Fraction(x, normalizer) for x in numer]
    vacuum = Interval(0, 0)
    if gb is not None:
        for i in range(4):
            vacuum = vacuum + gb[i].scale(v[i])
        vacuum = vacuum.square()
    result = []
    for t in range(TIMES):
        value = Interval(0, 0)
        for pair, (i, j) in enumerate(PAIRS):
            coefficient = v[i] * v[j] * (1 if i == j else 2)
            value = value + intervals[pair * TIMES + t].scale(coefficient)
        result.append(value - vacuum)
    return result


def nuisance(channel, gstar, rest=False):
    if rest:
        return 4 * (gstar**4 + gstar**8)
    return (4 if channel == "E" else 1) * gstar**4


def periodic_ratio(x, T, t):
    return (x + x**(T - 2*t - 1)) / (1 + x**(T - 2*t))


def grid_lower(value, T, t):
    """Largest grid m/GRID with periodic ratio <= the rational value."""
    require(0 <= value <= 1 and T - 2*t >= 2, "invalid ratio inversion")
    a = T - 2*t
    grid_a = GRID**a
    grid_prev = GRID**(a - 1)
    p, q = value.numerator, value.denominator
    low, high = 0, GRID + 1
    while high - low > 1:
        mid = (low + high) // 2
        m_prev = mid**(a - 1)
        lhs = q * (mid * grid_prev + GRID * m_prev)
        rhs = p * (grid_a + mid * m_prev)
        if lhs <= rhs:
            low = mid
        else:
            high = mid
    return low


def exponential_upper(d):
    return 1 + d + d*d / (2 * (1 - d/3))


def ratio_test(intervals, T, t, delta):
    if intervals[t + 1].low <= delta or intervals[t].high <= 0:
        return 0, None, "NO_SIGNAL"
    ratio = (intervals[t + 1].low - delta) / intervals[t].high
    if ratio > 1:
        return 0, ratio, "INCOMPATIBLE"
    return grid_lower(ratio, T, t), ratio, "ELIGIBLE"


def exact_string(value):
    return str(value.numerator) + "/" + str(value.denominator)


def comparison(sum_num, sum_sq_num, n, denom_d, gstar):
    denom = GRID**n
    g = Fraction(sum_num, denom)
    g2 = Fraction(sum_sq_num, denom**2)
    ratio = Fraction((denom + sum_num)**2, denom**2 + sum_sq_num)
    u = exponential_upper(Fraction(1, denom_d))
    return {
        "sum_y": exact_string(g),
        "sum_y_float": float(g),
        "sum_y2": exact_string(g2),
        "sum_y2_float": float(g2),
        "gstar": exact_string(gstar),
        "g_exceeds": g > gstar,
        "purity_ratio": exact_string(ratio),
        "purity_ratio_float": float(ratio),
        "exp_upper": exact_string(u),
        "ratio_exceeds": ratio > u,
        "kappa_descriptive": 2 * math.log1p(float(g)) - math.log1p(float(g2)),
    }


def reduce(point):
    L, T = point["L"], point["T"]
    n = T // 4
    entries = point["streams"]
    require(len(entries) >= 2, "at least two manifest streams required")
    require(len({e["seed"] for e in entries}) == len(entries), "duplicate stream seeds")
    require(len({e["sha256"].lower() for e in entries}) == len(entries), "duplicate stream seals")
    reference = None
    stream_reports = []
    streams = []
    for entry in entries:
        classes, mean, var, retained, report = stream_statistics(point, entry)
        require(reference is None or reference == classes, "stream class schemas differ")
        reference = classes
        stream_reports.append(report)
        if retained:
            streams.append((mean, var, retained))
    output = {
        "point": point["point"], "L": L, "T": T, "beta": point["beta"],
        "streams": stream_reports,
    }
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
    output["variance_source_counts"] = {
        "within": int(np.count_nonzero(within >= between)),
        "between": int(np.count_nonzero(between > within)),
    }
    output["retained_measurements"] = sum(s[2] for s in streams)
    output["directions"] = []
    directions = {}
    width = len(PAIRS) * TIMES
    for ix, label in enumerate(reference):
        kind, cid = label
        rest = label == ("G", 0)
        base = pooled[ix*width:(ix+1)*width]
        adaptive, report = gevp_direction(base, pooled[-4:] if rest else None)
        directions[label] = list(UNITS) + ([] if adaptive is None else [adaptive])
        output["directions"].append({"channel": kind, "class": cid, **report})

    output["tests"] = []
    for k in ENVELOPES:
        all_intervals = padded_intervals(pooled, se, k)
        forms = {}
        for ix, label in enumerate(reference):
            values = all_intervals[ix*width:(ix+1)*width]
            gb = all_intervals[-4:] if label == ("G", 0) else None
            forms[label] = [(num, vector_correlators(values, num, gb))
                            for num in directions[label]]
        envelope = []
        for d_denom, gstar in SEED_BOUNDS:
            sum_num = sum_sq_num = 0
            counts = Counter()
            contributions = {kind: 0 for kind in ("G", "P", "E")}
            winners = []
            incompatible = []
            for label, (key, mult) in reference.items():
                kind, cid = label
                delta = nuisance(kind, gstar, label == ("G", 0))
                best = 0
                best_info = None
                for numer, vec in forms[label]:
                    for t in range(TIMES - 1):
                        x, ratio, status = ratio_test(vec, T, t, delta)
                        counts[status] += 1
                        if status == "INCOMPATIBLE":
                            incompatible.append({
                                "channel": kind, "class": cid, "vector": numer,
                                "t": t, "ratio": exact_string(ratio),
                            })
                        if x > best:
                            best = x
                            best_info = {
                                "vector": numer, "t": t, "ratio": exact_string(ratio),
                                "next_low": exact_string(vec[t+1].low),
                                "prev_high": exact_string(vec[t].high),
                            }
                y_num = best**n
                sum_num += mult * y_num
                sum_sq_num += mult * y_num**2
                contributions[kind] += mult * y_num
                winners.append({
                    "channel": kind, "class": cid, "key": key, "multiplicity": mult,
                    "x_grid": best, "weight": float(Fraction(y_num, GRID**n)),
                    "total_weight": float(Fraction(mult * y_num, GRID**n)),
                    "choice": best_info,
                })
            result = comparison(sum_num, sum_sq_num, n, d_denom, gstar)
            result.update(
                k=k, d_denom=d_denom, counts=dict(counts),
                incompatible=incompatible,
                channel_weights={kind: exact_string(Fraction(num, GRID**n))
                                 for kind, num in contributions.items()},
                channel_weights_float={kind: float(Fraction(num, GRID**n))
                                       for kind, num in contributions.items()},
                dominant=sorted(winners, key=lambda row: row["total_weight"],
                                reverse=True)[:10],
                classes=winners,
            )
            result["status"] = (
                "UNRESOLVED_INTERVAL_INCOMPATIBILITY" if k == 6 and incompatible
                else "CONDITIONAL_EXCLUSION" if result["g_exceeds"] or result["ratio_exceeds"]
                else "NO_EXCLUSION"
            )
            envelope.append(result)
        output["tests"].extend(envelope)
    output["status"] = "COMPLETED_CONDITIONAL_REDUCTION"
    return output


def controls():
    T, n = 24, 6
    d_denom, gstar = SEED_BOUNDS[0]
    delta = nuisance("P", gstar)
    x = Fraction(1, 2)
    c = [(x**t + x**(T-t))/(1 + x**T) for t in range(TIMES)]
    ci = [Interval(v, v) for v in c]
    result = [ratio_test(ci, T, t, delta)[0] for t in range(TIMES-1)]
    two_level = comparison(max(result)**n, max(result)**(2*n), n, d_denom, gstar)
    require(two_level["g_exceeds"] or two_level["ratio_exceeds"], "two-level control failed")
    a, b = Fraction(1, 4), Fraction(1, 8)
    null = [(a**(T-t)*b**t + b**(T-t)*a**t)/(1+a**T+b**T) for t in range(TIMES)]
    ci = [Interval(v, v) for v in null]
    require(all(ratio_test(ci, T, t, delta)[0] == 0 for t in range(TIMES-1)),
            "excited-only null failed")
    monotone_count = 0
    for period in (24, 28, 32, 36, 40):
        for t in range(TIMES-1):
            previous = None
            for i in range(101):
                q = periodic_ratio(Fraction(i, 100), period, t)
                if previous is not None:
                    require(q > previous, "periodic ratio monotonicity failed")
                require(grid_lower(q, period, t) == i * GRID // 100, "grid inversion failed")
                monotone_count += 1
                previous = q
    orbit_report = {}
    for L in (12, 14, 16, 18, 20):
        glue = orbit_counts(L, 3)
        polyakov = orbit_counts(L, 2)
        require(sum(glue.values()) == L**3, "G orbit count failed")
        require(3*sum(polyakov.values()) == 3*L**2, "P orbit count failed")
        orbit_report[str(L)] = {
            "G_classes": len(glue), "G_states": sum(glue.values()),
            "P_classes": len(polyakov), "P_states": 3*sum(polyakov.values()),
            "E_states": 2,
        }
    for denom, g in SEED_BOUNDS:
        require((1+g)**2/(1+g*g) > exponential_upper(Fraction(1, denom)),
                "rational seed bound control failed")
    return {"status": "PASS", "two_level": two_level, "two_level_x": max(result),
            "excited_only_grid": 0, "ratio_grid_checks": monotone_count, "orbits": orbit_report}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--controls", action="store_true")
    parser.add_argument("--manifest", type=Path)
    args = parser.parse_args()
    require(args.controls != bool(args.manifest), "choose controls or a sealed manifest")
    if args.controls:
        result = controls()
    else:
        result = reduce(json.loads(args.manifest.read_text()))
    json.dump(result, sys.stdout, allow_nan=False, indent=2)
    print()


if __name__ == "__main__":
    main()

