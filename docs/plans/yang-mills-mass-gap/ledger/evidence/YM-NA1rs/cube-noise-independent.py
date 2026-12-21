#!/usr/bin/env python3
"""Independent sealed-pilot NA1rs cube/outer variance allocation reader."""

import argparse
import hashlib
import json
import math
import pathlib
import sys


N = 300
C = 8
N_SIDE = 2
W = 8
L_SIDE = 24
COMPONENTS = ("center", "broad", "half_wave_0", "half_wave_1", "half_wave_2", "half_wave_3")
RAW_SHA256 = "911b2377876ffaac0119feea2c8cbde1e22f72ca520cc2e72cc5656affce39b3"
LABELS = ("equilibrium_1", "equilibrium_2", "exterior_1", "exterior_2")
TOLERANCE = 1e-9
CANDIDATES = (8, 16, 32, 64)


def require(condition, description):
    if not condition:
        raise ValueError(description)


def finite(token):
    value = float(token)
    require(math.isfinite(value), "Nonfinite numeric value")
    return value


def scaled_close(a, b):
    return abs(a - b) <= TOLERANCE * max(1.0, abs(a), abs(b))


def header_values(line, keys):
    fields = line.split()
    require(fields[:1] == ["#"], "Missing header comment marker")
    require(fields[1::2] == list(keys), f"Unexpected header keys: {keys}")
    require(len(fields) == 1 + 2 * len(keys), "Wrong header width")
    return dict(zip(keys, fields[2::2]))


def check_header(lines):
    require(lines[0] == "# YM-NA1r forks v1", "Wrong format identifier")
    first = header_values(lines[1], ("group", "beta", "n", "window", "side"))
    require(first["group"] == "su2" and finite(first["beta"]) == 2.3235,
            "Wrong pilot gauge group or beta")
    require(tuple(int(first[key]) for key in ("n", "window", "side")) ==
            (N_SIDE, W, L_SIDE), "Wrong pilot geometry")

    second = header_values(lines[2], ("configs", "cubes", "therm", "separation", "outer_or"))
    require(tuple(int(second[key]) for key in
                  ("configs", "cubes", "therm", "separation", "outer_or")) ==
            (N, C, 500, 5, 4), "Wrong outer run table")

    third = header_values(lines[3], ("inner", "inner_or", "eps", "steps", "tests"))
    require((int(third["inner"]), int(third["inner_or"]), finite(third["eps"]),
             third["steps"], int(third["tests"])) == (20, 2, 0.25, "5", 6),
            "Wrong inner run table or flow/observable table")

    fourth = header_values(lines[4], ("seed", "inner_seed", "real_bytes", "gpu"))
    require(tuple(int(fourth[key]) for key in ("seed", "inner_seed", "real_bytes")) ==
            (7311001000, 7311001001, 4), "Wrong seed pair or real precision")
    # The prototype schema does not specify whether the gpu field is a backend
    # flag or device index; retain the explicit field and check the device line.
    require(fourth["gpu"] in ("0", "1", "true", "false"), "Invalid gpu field")
    device = header_values(lines[5], ("device",))
    require(int(device["device"]) == 0, "Wrong logical device")
    require(lines[6] ==
            "# columns: O config observed plaquette shift0 shift1 shift2 shift3 X... | "
            "Z config cube_id z0 z1 z2 z3 q weight label replica X...",
            "Wrong column specification")
    return fourth["gpu"]


def proposal_probabilities():
    # Original YM-NA1 registration: 5% uniform plus 95% product Gaussian,
    # width W/5 about the centered cube; normalize on 1-n,...,W-1.
    coordinates = range(1 - N_SIDE, W)
    center = (W - N_SIDE) / 2
    width = W / 5
    weights = {z: math.exp(-0.5 * ((z - center) / width) ** 2) for z in coordinates}
    total = math.fsum(weights.values())
    return {z: a / total for z, a in weights.items()}


def read_cube_contributions(data):
    require(data.endswith(b"# END\n"), "Missing complete-file terminator")
    text = data.decode("ascii")
    lines = text.splitlines()
    require(len(lines) == 7 + N * (1 + 4 * C) + 1, "Wrong physical line count")
    backend_field = check_header(lines)
    geom_probs = proposal_probabilities()

    batches = {(k, h): [] for k in range(len(COMPONENTS)) for h in ("L", "G")}
    line_index = 7
    replicas = set()
    for i in range(N):
        fields = lines[line_index].split()
        line_index += 1
        require(len(fields) == 8 + len(COMPONENTS)
                and fields[:3] == ["O", str(i), "observed"],
                f"Bad observed record at config {i}")
        finite(fields[3])  # measured plaquette
        require(all(0 <= int(z) < L_SIDE for z in fields[4:8]),
                f"Bad torus shift at config {i}")
        observed = [finite(m) for m in fields[8:]]
        cubes = {(k, h): [] for k in range(len(COMPONENTS)) for h in ("L", "G")}

        for j in range(C):
            rows = []
            geometry = None
            draw_weight = None
            for label_number, label in enumerate(LABELS):
                fields = lines[line_index].split()
                line_index += 1
                require(len(fields) == 11 + len(COMPONENTS)
                        and fields[:3] == ["Z", str(i), str(j)]
                        and fields[9] == label,
                        f"Bad fork order/schema at config {i}, cube {j}")
                corner = tuple(int(z) for z in fields[3:7])
                require(all(1 - N_SIDE <= z < W for z in corner),
                        f"Bad cube corner at config {i}, cube {j}")
                q = finite(fields[7])
                weight = finite(fields[8])
                require(0 < q <= 1 and weight > 0, "Invalid proposal weight")
                require(scaled_close(weight, 1.0 / (N_SIDE ** 4 * q)),
                        f"Importance weight mismatch at config {i}, cube {j}")
                q_expected = 0.05 / ((W + N_SIDE - 1) ** 4)
                q_expected += 0.95 * math.prod(geom_probs[z] for z in corner)
                require(scaled_close(q, q_expected),
                        f"Proposal probability mismatch at config {i}, cube {j}")
                repeated_geometry = (corner, fields[7], fields[8])
                if geometry is None:
                    geometry = repeated_geometry
                    draw_weight = weight
                else:
                    require(geometry == repeated_geometry,
                            f"Inconsistent fork geometry at config {i}, cube {j}")
                replica = int(fields[10])
                expected_replica = 1 + (4 * i + label_number) * C + j
                require(replica == expected_replica and replica not in replicas,
                        f"Bad replica index at config {i}, cube {j}")
                replicas.add(replica)
                rows.append([finite(m) for m in fields[11:]])

            f1, f2, g1, g2 = rows
            for k in range(len(COMPONENTS)):
                lower = draw_weight * (f1[k] - f2[k]) ** 2 / 2
                gap = draw_weight * (observed[k] - g1[k]) * (observed[k] - g2[k]) - lower
                require(math.isfinite(lower) and math.isfinite(gap), "Nonfinite contribution")
                cubes[(k, "L")].append(lower)
                cubes[(k, "G")].append(gap)

        for key in batches:
            batches[key].append(cubes[key])

    require(line_index == len(lines) - 1 and lines[line_index] == "# END",
            "Unexpected data after the complete pilot")
    require(len(replicas) == N * C * 4, "Replica count mismatch")
    return batches, backend_field


def mean(values):
    return math.fsum(values) / len(values)


def delete_block_error(config_means, block_count):
    # The registered partition assigns configuration i to floor(B*i/N).
    total_n = len(config_means)
    require(total_n >= block_count >= 2, "Invalid jackknife block count")
    assignments = [block_count * i // total_n for i in range(total_n)]
    delete_means = [
        mean([x for i, x in enumerate(config_means) if assignments[i] != block])
        for block in range(block_count)
    ]
    replicate_mean = mean(delete_means)
    return math.sqrt((block_count - 1) / block_count
                     * math.fsum((m - replicate_mean) ** 2 for m in delete_means))


def allocation_terms(config_means, within_b, block_count):
    error = delete_block_error(config_means, block_count)
    ns2 = len(config_means) * error ** 2
    cube_noise = within_b / C
    outer_raw = ns2 - cube_noise
    outer_plan = max(0.0, outer_raw)
    planning_variance = outer_plan + cube_noise
    return {
        "blocks": block_count,
        "se": error,
        "N_s2": ns2,
        "A_raw": outer_raw,
        "A_plan": outer_plan,
        "share": cube_noise / planning_variance if planning_variance > 0 else None,
        "raw_share": cube_noise / ns2 if ns2 > 0 else None,
    }


def summarize(cube_rows, component, quantity):
    require(len(cube_rows) == N and all(len(row) == C for row in cube_rows),
            "Incomplete contribution array")
    config_means = [mean(row) for row in cube_rows]
    conditional_variances = [
        math.fsum((value - average) ** 2 for value in row) / (C - 1)
        for row, average in zip(cube_rows, config_means)
    ]
    within_b = mean(conditional_variances)
    main = allocation_terms(config_means, within_b, 25)
    sensitivity = allocation_terms(config_means, within_b, 12)
    return {
        "mean": mean(config_means),
        "B": within_b,
        "se_12": sensitivity["se"],
        "se_25": main["se"],
        "effective_total": main["N_s2"],
        "within_component": within_b / C,
        "A_raw": main["A_raw"],
        "A_planning": main["A_plan"],
        "raw_share": main["raw_share"],
        "planning_share": main["share"],
        "se12_over_se25": sensitivity["se"] / main["se"] if main["se"] > 0 else None,
    }


def cost_proxy(cubes):
    # NA1rs allocation design, t=40: weighted by nominal link-work counts.
    # Outer work: separation 5 times 5 sweeps, four directions on the torus.
    outer = 5 * (1 + 4) * 4 * L_SIDE ** 4
    flow = 327680 * (cubes + 1)
    inner = 4 * 3 * 40 * cubes * 64
    return {"C": cubes, "outer": outer, "flow": flow, "inner": inner,
            "total": outer + flow + inner}


def calculate(data):
    input_hash = hashlib.sha256(data).hexdigest()
    require(input_hash == RAW_SHA256, "Raw SHA-256 does not match the registered seal")
    batches, _backend_field = read_cube_contributions(data)
    components = [
        {
            "component": COMPONENTS[k],
            "L": summarize(batches[(k, "L")], k, "L"),
            "G": summarize(batches[(k, "G")], k, "G"),
        }
        for k in range(len(COMPONENTS))
    ]
    broad = components[1]
    costs = {cubes: cost_proxy(cubes) for cubes in CANDIDATES}
    base = costs[8]["total"]
    c32_cost = costs[32]["total"]
    share = broad["G"]["planning_share"]
    cost_ok = 5 * c32_cost <= 8 * base
    choose_c32 = share is not None and share >= 0.5 and cost_ok
    return {
        "raw_sha256": input_hash,
        "configs": N,
        "cubes": C,
        "steps": [5],
        "components": components,
        "screen": {
            "G_planning_share": share,
            "t40_cost_C8": base,
            "t40_cost_C32": c32_cost,
            "cost_ratio": c32_cost / base,
            "diagnostic_flag": any(
                broad[h]["se_12"] > 1.5 * broad[h]["se_25"] for h in ("L", "G")
            ),
            "selected_C": 32 if choose_c32 else 8,
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pilot", type=pathlib.Path)
    args = parser.parse_args()
    try:
        result = calculate(args.pilot.read_bytes())
        # Reject any nonfinite aggregate, rather than serializing invalid JSON.
        print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    except (ValueError, OverflowError, OSError, UnicodeError) as exc:
        print(f"Independent reducer rejected pilot: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
