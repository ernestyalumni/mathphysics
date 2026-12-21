#!/usr/bin/env python3
"""Producer reduction of a YM-NA1r v1 file; fixed raw tests only.

See registration.md. The independent reducer must be developed separately.
"""
import json
import math
import sys
from pathlib import Path
from statistics import mean, variance

LABELS = ("equilibrium_1", "equilibrium_2", "exterior_1", "exterior_2")
TESTS = ("center", "broad", "half_wave_0", "half_wave_1", "half_wave_2", "half_wave_3")
MEASURES = ("lower", "upper", "gap", "old", "equilibrium_1_change", "equilibrium_2_change")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def numbers(tokens):
    values = [float(token) for token in tokens]
    require(all(map(math.isfinite, values)), "nonfinite data")
    return values


def read(path):
    """Read in record order, collecting one weighted vector per configuration."""
    with path.open() as stream:
        require(stream.readline() == "# YM-NA1r forks v1\n", "wrong title")
        meta = {}
        for _ in range(5):
            parts = stream.readline().split()
            require(parts[0] == "#" and len(parts) % 2 == 1, "invalid header")
            for k, v in zip(parts[1::2], parts[2::2]):
                require(k not in meta, "duplicate header key")
                meta[k] = v
        require(stream.readline().startswith("# columns: O config observed"), "missing columns")
        n, w, side, count, cubes, tests, seed, inner_seed = (
            int(meta[k]) for k in ("n", "window", "side", "configs", "cubes", "tests", "seed", "inner_seed")
        )
        steps = list(map(int, meta["steps"].split(",")))
        require(tests == len(TESTS) and count >= 2 and cubes >= 1, "invalid dimensions")
        require(n > 0 and w > 0 and side >= w + 2 * n and all(v % 2 == 0 for v in (n, w, side)),
                "invalid geometry")
        require(steps and steps[0] >= 0 and steps == sorted(steps), "invalid flow steps")
        require(inner_seed == seed + 1 and 0 <= seed < 2**64 - 1, "invalid seed")
        require(4 * count * cubes < 2**32, "replica range overflow")
        size = tests * len(steps)
        # Independently recalculate NA1's proposal from its mathematical definition.
        positions = range(1 - n, w)
        center = (w - n) / 2
        sigma = w / 5
        gaussian = {z: math.exp(-0.5 * ((z - center) / sigma) ** 2) for z in positions}
        normalizer = math.fsum(gaussian.values())
        gaussian = {z: value / normalizer for z, value in gaussian.items()}
        observations = []
        energies = []
        for i in range(count):
            line = stream.readline().split()
            require(line[:3] == ["O", str(i), "observed"] and len(line) == 8 + size,
                    f"invalid observation for configuration {i}")
            numbers(line[3:4])  # plaquette, diagnostic only
            require(all(0 <= int(v) < side for v in line[4:8]), "invalid translate")
            observed = numbers(line[8:])
            observations.append(observed)
            # Each component's per-cube contributions are kept together.
            sums = [[0.0] * len(MEASURES) for _ in range(size)]
            for j in range(cubes):
                forks = []
                common = None
                for f, label in enumerate(LABELS):
                    row = stream.readline().split()
                    require(row[:3] == ["Z", str(i), str(j)] and len(row) == 11 + size,
                            f"malformed fork at {i}/{j}/{label}")
                    corner = tuple(map(int, row[3:7]))
                    q, weight = numbers(row[7:9])
                    require(all(z in gaussian for z in corner), "invalid cube corner")
                    require(q > 0 and weight > 0, "invalid weight")
                    expected = 0.05 / len(gaussian)**4 + 0.95 * math.prod(gaussian[z] for z in corner)
                    require(math.isclose(q, expected, rel_tol=1e-12), "proposal mismatch")
                    require(math.isclose(weight, 1 / (n**4 * q), rel_tol=1e-12), "weight mismatch")
                    require(row[9] == label and int(row[10]) == 1 + (4 * i + f) * cubes + j,
                            "fork label or replica mismatch")
                    identity = (corner, q, weight)
                    if common is None:
                        common = identity
                    require(identity == common, "cube metadata differ between forks")
                    forks.append(numbers(row[11:]))
                for k, (o, f1, f2, g1, g2) in enumerate(zip(observed, *forks)):
                    lower = weight * (f1 - f2)**2 / 2
                    upper = weight * (o - g1) * (o - g2)
                    old = weight * ((o - f1)**2 + (o - f2)**2) / 4
                    values = (lower, upper, upper - lower, old, weight * (f1 - o), weight * (f2 - o))
                    for m, value in enumerate(values):
                        sums[k][m] += value
            energies.append([[value / cubes for value in total] for total in sums])
        require(stream.readline() == "# END\n" and not stream.read(), "missing or misplaced end marker")
    return meta, steps, observations, energies


def reduce_component(observed, energies):
    count = len(observed)
    blocks = min(25, count)

    def estimate(indices):
        e = [mean(energies[i][m] for i in indices) for m in range(len(MEASURES))]
        v = variance(observed[i] for i in indices) if len(indices) >= 2 else None
        ratios = [value / v if v and v > 0 else None for value in e[:4]]
        return [v, *e, *ratios]

    full = estimate(range(count))
    deleted = [
        estimate([i for i in range(count) if i * blocks // count != b])
        for b in range(blocks)
    ]
    names = ("variance", *MEASURES, "lower_ratio", "upper_ratio", "gap_ratio", "old_ratio")
    result = {}
    for name, value, repl in zip(names, full, zip(*deleted)):
        se = None
        if value is not None and all(v is not None for v in repl):
            center = mean(repl)
            se = math.sqrt((blocks - 1) / blocks * math.fsum((v - center)**2 for v in repl))
        result[name] = {"mean": value, "se": se}

    low, gap = result["lower"], result["gap"]
    low_error, gap_error = low["se"], gap["se"]
    if gap_error is None or low_error is None:
        status = "UNRESOLVED"
    elif gap["mean"] < -3 * gap_error:
        status = "REVIEW"
    elif low["mean"] - 3 * low_error > 0 and gap["mean"] + 3 * gap_error <= 0.10 * (low["mean"] - 3 * low_error):
        status = "EMPIRICALLY_NARROW"
    else:
        status = "UNRESOLVED"
    result["status"] = status
    return result


def reduce(path):
    meta, steps, observations, energies = read(path)
    rows = []
    for k, column in enumerate(zip(*observations)):
        level, component = divmod(k, len(TESTS))
        result = reduce_component(column, [config[k] for config in energies])
        rows.append({"level": level, "steps": steps[level], "test": TESTS[component], **result})

    calibration = None
    if (meta["group"] == "su2" and float(meta["beta"]) == 0
            and int(meta["inner"]) == 1 and int(meta["inner_or"]) == 0
            and int(meta["outer_or"]) == 0 and steps[0] == 0):
        target = 1 + 2 / int(meta["n"])
        comparisons = []
        for row in rows[:2]:
            for name, expected in (("lower_ratio", target), ("upper_ratio", target), ("gap", 0)):
                value = row[name]
                passed = value["se"] is not None and abs(value["mean"] - expected) <= 3.5 * value["se"]
                comparisons.append({"test": row["test"], "measure": name, "target": expected, "pass": passed})
        calibration = {"pass": all(v["pass"] for v in comparisons), "comparisons": comparisons}
    return {"input": str(path), "header": meta, "blocks": min(25, len(observations)),
            "components": rows, "haar_calibration": calibration}


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("usage: python3 reduce.py FILE...")
    for filename in sys.argv[1:]:
        print(json.dumps(reduce(Path(filename)), indent=2, allow_nan=False))
