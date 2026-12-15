"""Check sealed independent R482 readers and report registered pilot diagnostics."""

import argparse
from collections import Counter
import json
import math
from pathlib import Path
from statistics import fmean, variance


FRAMES = (32, 256, 2048)
CORRECTIONS = (0.0, 0.0, -0.9)
STRIDE = (4, 8, 64)
TOLERANCE = 2e-11


def require(test, description):
    if not test:
        raise ValueError(description)


def read_rows(path, cell, mode, replica):
    rows = [line.split() for line in path.read_text().splitlines()]
    key = (cell, mode, replica)
    require(len(rows) == FRAMES[cell] + 1, f"{path.name}: row count")
    frames = []
    for index, row in enumerate(rows[:-1]):
        require(len(row) == 11 and row[0] == "sheet", f"{path.name}: frame schema")
        require(tuple(map(int, row[1:5])) == (*key, index), f"{path.name}: frame key")
        stages = tuple(map(int, row[5:7]))
        probabilities = tuple(map(float, row[7:]))
        require(all(0 <= k <= 16 for k in stages), f"{path.name}: stage range")
        require(all(0 < p < 1 for p in probabilities), f"{path.name}: endpoint range")
        if cell == 0:
            require(all(abs(p - 1 / 17) <= 2e-15 for p in probabilities),
                    f"{path.name}: uniform control")
        frames.append((stages, probabilities))
    footer = rows[-1]
    require(len(footer) == 6 and footer[0] == "switches", f"{path.name}: footer schema")
    require(tuple(map(int, footer[1:4])) == key, f"{path.name}: footer key")
    refreshes, switches = map(int, footer[4:])
    require(refreshes == FRAMES[cell] * STRIDE[cell] // 4 and 0 <= switches <= refreshes,
            f"{path.name}: footer counts")
    return frames, (refreshes, switches)


def match(primary, independent, cell, mode, replica):
    left, foot = read_rows(primary, cell, mode, replica)
    right, other_foot = read_rows(independent, cell, mode, replica)
    require(foot == other_foot, f"{primary.name}: switch mismatch")
    error = 0.0
    for (stages, values), (other_stages, other_values) in zip(left, right):
        require(stages == other_stages, f"{primary.name}: stage mismatch")
        error = max(error, *(abs(x - y) for x, y in zip(values, other_values)))
    require(error <= TOLERANCE, f"{primary.name}: endpoint discrepancy {error}")
    return left, foot, error


def pair_means(frames, offset):
    return tuple(fmean(values[i] for _, values in frames) for i in (offset, offset + 1))


def posterior_report(chains, offset):
    all_frames = [frame for chain in chains for frame in chain]
    p0, p16 = pair_means(all_frames, offset)
    first = [frame for chain in chains for frame in chain[:len(chain) // 2]]
    last = [frame for chain in chains for frame in chain[len(chain) // 2:]]
    influence = [[values[offset + 1] / p16 - values[offset] / p0
                  for _, values in chain] for chain in chains]
    block_variance = {}
    for length in (1, 8, 16, 32, 64, 128, 256, 512):
        blocks = [fmean(chain[i:i + length]) for chain in influence
                  for i in range(0, len(chain) - length + 1, length)]
        if len(blocks) >= 2:
            block_variance[length] = {"blocks": len(blocks),
                                      "length_times_variance": length * variance(blocks)}
    return {"p0": p0, "p16": p16, "log_ratio": math.log(p16 / p0),
            "first_half": pair_means(first, offset), "second_half": pair_means(last, offset),
            "replica_endpoint_means": [pair_means(chain, offset) for chain in chains],
            "influence_blocks": block_variance}


def mode_report(chains, footers):
    frames = [frame for chain in chains for frame in chain]
    counts = [Counter(stages[i] for stages, _ in frames) for i in (0, 1)]
    return {
        "before": [counts[0][k] for k in range(17)],
        "after": [counts[1][k] for k in range(17)],
        "switch_fraction": sum(n for _, n in footers) / sum(n for n, _ in footers),
        "replica_refreshes_switches": footers,
        "mean_logged_jump": fmean(abs(k - l) for (k, l), _ in frames),
        "raw": posterior_report(chains, 0),
        "joint": posterior_report(chains, 2),
    }


def segments(chains, offset, correction, count):
    length = len(chains[0]) // count
    pairs = [pair_means([frame for chain in chains for frame in chain[i:i + length]],
                        offset) for i in range(0, len(chains[0]), length)]
    return [math.log(p16 / p0) + correction for p0, p16 in pairs]


def round_trip(chain):
    events = []
    for index, ((_, stage), _) in enumerate(chain):
        if stage in (0, 16) and (not events or events[-1][1] != stage):
            events.append((index, stage))
    return {"alternating_hits": len(events), "first_round_trip": events[:3]}


def report_frozen_bias(result, chains, mode, cell):
    correction = CORRECTIONS[cell]
    for name, offset in (("raw", 0), ("joint", 2)):
        posterior = result[name]
        posterior["log_ratio"] += correction
        posterior["halves_log_ratio"] = segments(chains, offset, correction, 2)
        posterior["quarters_log_ratio"] = segments(chains, offset, correction, 4)
        posterior["replica_halves_log_ratio"] = [
            segments([chain], offset, correction, 2) for chain in chains]
        posterior["replica_quarters_log_ratio"] = [
            segments([chain], offset, correction, 4) for chain in chains]
        posterior["device_log_ratio"] = {
            device: segments(subset, offset, correction, 1)[0]
            for device, subset in (("desktop", chains[:2]), ("laptop", chains[2:]))}
    result["endpoint_paths"] = [round_trip(chain) for chain in chains]
    after = result["after"]
    ratio = max(after) / min(after) if min(after) else None
    result["occupancy_ratio"] = ratio
    own = result["raw" if mode == 0 else "joint"]
    h0, h1 = own["halves_log_ratio"]
    result["half_difference"] = abs(h0 - h1)
    if cell == 2:
        result["predictions"] = {
            "occupancy_ratio_below_six": ratio is not None and ratio < 6,
            "every_replica_recorded_round_trip": all(
                len(path["first_round_trip"]) == 3 for path in result["endpoint_paths"]),
            "half_difference_at_most_point15": result["half_difference"] <= .15,
        }
    return own


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cell", type=int, choices=range(3))
    parser.add_argument("primary", type=Path)
    parser.add_argument("independent", type=Path)
    args = parser.parse_args()
    report = {"cell": args.cell, "matched_frames": 8 * FRAMES[args.cell]}
    worst = 0.0
    for mode in (0, 1):
        chains, footers = [], []
        for replica in range(4):
            name = f"c{args.cell}m{mode}r{replica}.rows"
            chain, footer, error = match(args.primary / name, args.independent / name,
                                         args.cell, mode, replica)
            chains.append(chain)
            footers.append(footer)
            worst = max(worst, error)
        result = mode_report(chains, footers)
        chosen = report_frozen_bias(result, chains, mode, args.cell)
        if args.cell == 0:
            require(chosen["log_ratio"] == 0, "uniform control log ratio")
        report[f"mode{mode}"] = result
    report["maximum_absolute_reader_error"] = worst
    mode0 = report["mode0"]["raw"]["log_ratio"]
    mode1 = report["mode1"]["joint"]["log_ratio"]
    report["endpoint_correction"] = CORRECTIONS[args.cell]
    report["mode_difference"] = abs(mode0 - mode1)
    report["mode_difference_prediction"] = report["mode_difference"] <= .15
    print(json.dumps(report, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
