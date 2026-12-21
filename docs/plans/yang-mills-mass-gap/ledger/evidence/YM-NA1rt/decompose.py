#!/usr/bin/env python3
"""Decompose the sealed NA1rt t40 per-configuration L and gap variance.

The existing producer reader validates the raw schema first. A second
pass retains the per-cube terms needed for the new variance calculation.
"""
import hashlib
import importlib.util
import json
import math
import sys
from pathlib import Path
from statistics import mean, variance

sys.dont_write_bytecode = True

SEALED_SHA256 = "b33d490a602e9b41b10eac154d268987f31f52a32f3688494c6581bfec013b42"
COMPONENTS = ("center", "broad", "half_wave_0", "half_wave_1", "half_wave_2", "half_wave_3")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            sha.update(chunk)
    return sha.hexdigest()


def load_producer():
    source = Path(__file__).resolve().parent.parent / "YM-NA1rp" / "reduce.py"
    spec = importlib.util.spec_from_file_location("na1rp_producer", source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def cube_samples(path):
    require(digest(path) == SEALED_SHA256, "raw file hash differs from sealed pilot")
    producer = load_producer()
    meta, steps, observations, energies = producer.read(path)
    count, cubes = int(meta["configs"]), int(meta["cubes"])
    require(count == 600 and cubes == 32 and steps == [5], "unexpected registered geometry")
    require(meta["group"] == "su2" and float(meta["beta"]) == 2.3235
            and int(meta["n"]) == 2 and int(meta["window"]) == 8 and int(meta["side"]) == 24
            and int(meta["seed"]) == 7311001100 and int(meta["inner_seed"]) == 7311001101
            and int(meta["inner"]) == 40, "unexpected registered run")

    # [component][configuration][cube][H]; H=0 lower, H=1 signed gap.
    samples = [[] for _ in COMPONENTS]
    with path.open() as stream:
        # The frozen producer reader already checked the schema and order.
        for _ in range(7):
            next(stream)
        for i in range(count):
            observed = [float(v) for v in next(stream).split()[8:]]
            require(observed == observations[i], "observation changed in second read")
            terms = [[] for _ in COMPONENTS]
            for _ in range(cubes):
                rows = [next(stream).split() for _ in range(4)]
                weight = float(rows[0][8])
                forks = [[float(v) for v in row[11:]] for row in rows]
                for k, (o, f1, f2, g1, g2) in enumerate(zip(observed, *forks)):
                    lower = weight * (f1 - f2) ** 2 / 2
                    gap = weight * (o - g1) * (o - g2) - lower
                    terms[k].append((lower, gap))
            for k, config in enumerate(terms):
                for h, old_column in [(0, 0), (1, 2)]:
                    require(math.isclose(mean(draw[h] for draw in config), energies[i][k][old_column],
                                         rel_tol=1e-9, abs_tol=1e-9),
                            "per-configuration cube terms disagree with frozen producer")
                samples[k].append(config)
        require(next(stream) == "# END\n" and not stream.read(), "second read did not end")
    require(digest(path) == SEALED_SHA256, "pilot changed during calculation")
    return samples, steps, count, cubes


def jackknife_error(values, blocks):
    count = len(values)
    replicates = [
        mean(value for i, value in enumerate(values) if i * blocks // count != block)
        for block in range(blocks)
    ]
    center = mean(replicates)
    return math.sqrt((blocks - 1) / blocks
                     * math.fsum((replicate - center) ** 2 for replicate in replicates))


def decompose(rows, count, cubes):
    config_means = [mean(row) for row in rows]
    b = mean(variance(row) for row in rows)
    se12 = jackknife_error(config_means, 12)
    se25 = jackknife_error(config_means, 25)
    total = count * se25**2
    within = b / cubes
    a_raw = total - within
    a_planning = max(0.0, a_raw)
    planning_total = a_planning + within
    return {
        "mean": mean(config_means),
        "B": b,
        "se_12": se12,
        "se_25": se25,
        "effective_total": total,
        "within_component": within,
        "A_raw": a_raw,
        "A_planning": a_planning,
        "raw_share": within / total if total > 0 else None,
        "planning_share": within / planning_total if planning_total > 0 else None,
        "se12_over_se25": se12 / se25 if se25 > 0 else None,
    }


def cost_proxy(cubes):
    outer = 4 * 24**4 * 5 * 5
    flow = 4 * (cubes + 1) * 5 * 4 * 8**4
    inner = 4 * cubes * 40 * 3 * 4 * 2**4
    return outer + flow + inner


def calculate(path):
    samples, steps, count, cubes = cube_samples(path)
    rows = []
    for name, component in zip(COMPONENTS, samples):
        row = {"component": name}
        for h, label in enumerate(("L", "G")):
            row[label] = decompose([[draw[h] for draw in config] for config in component],
                                   count, cubes)
        rows.append(row)
    broad = rows[1]
    share = broad["G"]["planning_share"]
    c8, c32 = cost_proxy(8), cost_proxy(32)
    cost_ratio = c32 / c8
    screen = {
        "G_planning_share": share,
        "t40_cost_C8": c8,
        "t40_cost_C32": c32,
        "cost_ratio": cost_ratio,
        "diagnostic_flag": any(broad[h]["se_12"] > 1.5 * broad[h]["se_25"] for h in ("L", "G")),
        "selected_C": 32 if share is not None and share >= 0.5 and cost_ratio <= 1.6 else 8,
    }
    return {"raw_sha256": SEALED_SHA256, "configs": count, "cubes": cubes,
            "steps": steps, "components": rows, "screen": screen}


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: python3 decompose.py SEALED_PILOT")
    print(json.dumps(calculate(Path(sys.argv[1])), indent=2, allow_nan=False))
