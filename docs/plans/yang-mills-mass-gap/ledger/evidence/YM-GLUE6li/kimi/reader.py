from __future__ import annotations

import csv
import hashlib
import io
import itertools
import json
import math
import os
import re
import sys
import tempfile
from pathlib import Path


SCHEMA = "GLUE6LI-paired-pilot-reduction-v1"
INPUT_SCHEMA = "GLUE6LI-paired-pilot-v1"
STARTS = ("cold", "haar")
CHECKPOINTS = (100, 200)
KINDS = ("row0", "row1", "difference")
HASH_RE = re.compile(r"[0-9a-f]{64}\Z")
OUTER = (
    {"chain": 0, "round": 500, "seed": 7326061100},
    {"chain": 0, "round": 540, "seed": 7326061100},
    {"chain": 1, "round": 500, "seed": 7326061101},
    {"chain": 1, "round": 540, "seed": 7326061101},
)
INNER_SEEDS = [7326061200, 7326061201, 7326061202, 7326061203]
V_KEY = ((3, -1, 0, 0), 1)
QUALIFICATION = (
    "four exploratory finite-warm-up pins, finite-time endpoints, "
    "no stationarity/statistical coverage/upper bound"
)


class ReductionError(Exception):
    pass


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ReductionError(message)


def unique_json_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ReductionError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def reject_json_constant(value):
    raise ReductionError(f"non-finite JSON constant: {value}")


def validate_finite_tree(value, where="value") -> None:
    if isinstance(value, float):
        require(math.isfinite(value), f"non-finite number at {where}")
    elif isinstance(value, list):
        for index, item in enumerate(value):
            validate_finite_tree(item, f"{where}[{index}]")
    elif isinstance(value, dict):
        for key, item in value.items():
            validate_finite_tree(item, f"{where}.{key}")


def exact_keys(value, keys, where: str) -> None:
    require(isinstance(value, dict), f"{where} must be an object")
    require(set(value) == set(keys), f"wrong keys in {where}")


def read_bytes(path: Path) -> bytes:
    require(path.is_file(), f"not a regular file: {path}")
    with path.open("rb") as handle:
        return handle.read()


def parse_manifest(raw: bytes):
    try:
        text = raw.decode("utf-8")
        manifest = json.loads(
            text,
            object_pairs_hook=unique_json_object,
            parse_constant=reject_json_constant,
        )
    except ReductionError:
        raise
    except Exception as exc:
        raise ReductionError(f"invalid manifest.json: {exc}") from exc

    validate_finite_tree(manifest, "manifest")
    keys = (
        "geometry_sha256",
        "source_sha256",
        "library_sha256",
        "host_source_sha256",
        "geometry_source_sha256",
        "geometry_files_sha256",
        "dependency_sha256",
        "schema",
        "beta",
        "cases",
        "pairs",
        "checkpoints",
        "mode",
        "outer",
        "inner_seeds",
        "producer_checks",
        "stage_a_gate",
        "outer_seconds",
        "inner_seconds",
        "outer_trajectory_sha256",
        "sha256",
        "wall_seconds",
        "status",
    )
    exact_keys(manifest, keys, "manifest")
    require(manifest["schema"] == INPUT_SCHEMA, "wrong input schema")
    require(manifest["beta"] == "2.3898", "wrong beta")
    require(type(manifest["cases"]) is int and manifest["cases"] == 4,
            "wrong cases")
    require(type(manifest["pairs"]) is int and manifest["pairs"] == 128,
            "wrong pairs")
    require(manifest["checkpoints"] == [100, 200], "wrong checkpoints")
    require(manifest["mode"] == "scaled-maximal", "wrong mode")
    require(manifest["inner_seeds"] == INNER_SEEDS, "wrong inner seeds")
    require(manifest["status"] == "complete", "manifest is not complete")

    require(isinstance(manifest["outer"], list) and len(manifest["outer"]) == 4,
            "wrong outer array")
    for index, expected in enumerate(OUTER):
        actual = manifest["outer"][index]
        exact_keys(actual, ("chain", "round", "seed"), f"outer[{index}]")
        for key in ("chain", "round", "seed"):
            require(type(actual[key]) is int, f"non-integer outer {key}")
        require(actual == expected, f"wrong outer entry {index}")

    for key in (
        "geometry_sha256",
        "source_sha256",
        "library_sha256",
        "host_source_sha256",
        "geometry_source_sha256",
        "outer_trajectory_sha256",
    ):
        value = manifest[key]
        require(isinstance(value, str) and HASH_RE.fullmatch(value) is not None,
                f"invalid {key}")

    for key in ("outer_seconds", "inner_seconds", "wall_seconds"):
        value = manifest[key]
        require(type(value) in (int, float), f"non-numeric {key}")
        if type(value) is float:
            require(math.isfinite(value), f"non-finite {key}")

    # Object-valued provenance and gate payloads are recursively checked for
    # finite numbers above; their internal schemas belong to the external
    # provenance checker.
    seals = manifest["sha256"]
    exact_keys(seals, ("pins.csv", "endpoints.csv"), "manifest.sha256")
    for name in ("pins.csv", "endpoints.csv"):
        require(isinstance(seals[name], str)
                and HASH_RE.fullmatch(seals[name]) is not None,
                f"invalid raw seal for {name}")

    checks = manifest["producer_checks"]
    exact_keys(
        checks,
        ("fixed_pins_unchanged", "norms_passed",
         "rejection_cap_hits", "envelope_failures"),
        "producer_checks",
    )
    require(checks["fixed_pins_unchanged"] is True,
            "fixed pins were not certified unchanged")
    require(checks["norms_passed"] is True, "producer norms were not certified")
    require(type(checks["rejection_cap_hits"]) is int
            and checks["rejection_cap_hits"] == 0,
            "nonzero rejection cap hits")
    require(type(checks["envelope_failures"]) is int
            and checks["envelope_failures"] == 0,
            "nonzero envelope failures")
    return manifest


def geometry_sites():
    b = set(itertools.product(range(-2, 4), repeat=4))
    c = set(itertools.product((0, 1), repeat=4))
    y = set(itertools.product((2, 3), (-2, -1), (0, 1), (0, 1)))
    i = {site for site in y if site[0] == 2 and site[1] == -1}
    z_sites = sorted(b - c - y)
    shell_sites = sorted(y - i)
    require(len(z_sites) * 4 == 5056, "internal z geometry error")
    require(len(shell_sites) * 4 == 48, "internal shell0 geometry error")
    require(V_KEY[0] in shell_sites, "V link is not in shell0")
    return z_sites, shell_sites


def parse_int(value: str, where: str) -> int:
    try:
        return int(value)
    except Exception as exc:
        raise ReductionError(f"invalid integer at {where}") from exc


def parse_quaternion(fields, where: str):
    require(len(fields) == 4, f"wrong quaternion width at {where}")
    try:
        q = tuple(float(value) for value in fields)
    except Exception as exc:
        raise ReductionError(f"invalid quaternion at {where}") from exc
    require(all(math.isfinite(value) for value in q),
            f"non-finite quaternion at {where}")
    return q


def squared_norm(vector) -> float:
    return math.fsum(value * value for value in vector)


def check_unit_norm(q, tolerance: float, where: str) -> None:
    require(len(q) == 4 and all(math.isfinite(value) for value in q),
            f"invalid quaternion at {where}")
    norm2 = squared_norm(q)
    require(math.isfinite(norm2) and abs(norm2 - 1.0) <= tolerance,
            f"quaternion norm failure at {where}")


def quaternion_multiply(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    cross = (
        a2 * b3 - a3 * b2,
        a3 * b1 - a1 * b3,
        a1 * b2 - a2 * b1,
    )
    return (
        math.fsum((a0 * b0, -a1 * b1, -a2 * b2, -a3 * b3)),
        math.fsum((a0 * b1, b0 * a1, -cross[0])),
        math.fsum((a0 * b2, b0 * a2, -cross[1])),
        math.fsum((a0 * b3, b0 * a3, -cross[2])),
    )


def quaternion_conjugate(q):
    return (q[0], -q[1], -q[2], -q[3])


def subtract4(a, b):
    return tuple(a[index] - b[index] for index in range(4))


def csv_reader(raw: bytes):
    try:
        stream = io.TextIOWrapper(
            io.BytesIO(raw), encoding="utf-8", newline=""
        )
    except Exception as exc:
        raise ReductionError(f"cannot decode CSV: {exc}") from exc
    return stream, csv.reader(stream, strict=True)


def next_row(reader, where: str):
    try:
        return next(reader)
    except StopIteration as exc:
        raise ReductionError(f"unexpected end of {where}") from exc


def finish_csv(reader, where: str) -> None:
    try:
        extra = next(reader)
    except StopIteration:
        return
    raise ReductionError(f"extra rows in {where}: {extra!r}")


def parse_pins(raw: bytes, z_sites, shell_sites):
    header = [
        "case", "kind", "t", "x", "u", "v", "dir",
        "q0", "q1", "q2", "q3",
    ]
    pins = [
        {"z": {}, "shell0": {}, "shell1": {}}
        for _ in range(4)
    ]
    stream, reader = csv_reader(raw)
    with stream:
        require(next_row(reader, "pins.csv") == header, "wrong pins.csv header")
        for case in range(4):
            for kind, sites in (("z", z_sites), ("shell0", shell_sites)):
                for site in sites:
                    for direction in range(4):
                        row = next_row(reader, "pins.csv")
                        require(len(row) == 11, "wrong pins.csv row width")
                        actual = (
                            parse_int(row[0], "pins case"),
                            row[1],
                            parse_int(row[2], "pins t"),
                            parse_int(row[3], "pins x"),
                            parse_int(row[4], "pins u"),
                            parse_int(row[5], "pins v"),
                            parse_int(row[6], "pins dir"),
                        )
                        expected = (case, kind, *site, direction)
                        require(actual == expected,
                                f"pins.csv order/key failure: {actual} != {expected}")
                        q = parse_quaternion(row[7:11], "pins.csv")
                        check_unit_norm(q, 1e-12, f"pins {actual}")
                        pins[case][kind][(site, direction)] = q
        finish_csv(reader, "pins.csv")

    # Each case is an independent stationary snapshot. Both experimental rows
    # use that case's z pins, and shell1 is derived locally without a raw file.
    for case in range(4):
        pins[case]["shell1"] = {
            key: (
                tuple(-value for value in q)
                if key == V_KEY else q
            )
            for key, q in pins[case]["shell0"].items()
        }
    return pins


def construct_frame(z_pins):
    u1_inverse = quaternion_conjugate(z_pins[((1, 0, -1, 0), 2)])
    t1 = z_pins[((1, 0, -1, 0), 0)]
    u2 = z_pins[((2, 0, -1, 0), 2)]
    frame = quaternion_multiply(
        quaternion_multiply(u1_inverse, t1), u2
    )
    check_unit_norm(frame, 1e-10, "case pinned frame P")
    return frame


def parse_endpoints(raw: bytes, inverse_frames):
    require(len(inverse_frames) == 4, "four case inverse frames are required")
    header = [
        "case", "start", "pair", "sweep",
        "d000", "d001", "d002", "d003",
        "d100", "d101", "d102", "d103",
    ]
    data = [
        {
            start: [[None, None] for _ in range(64)]
            for start in STARTS
        }
        for _ in range(4)
    ]
    stream, reader = csv_reader(raw)
    with stream:
        require(next_row(reader, "endpoints.csv") == header,
                "wrong endpoints.csv header")
        for case in range(4):
            inverse_frame = inverse_frames[case]
            for start in STARTS:
                for local_pair in range(64):
                    raw_pair = local_pair + (64 if start == "haar" else 0)
                    for sweep_index, sweep in enumerate(CHECKPOINTS):
                        row = next_row(reader, "endpoints.csv")
                        require(len(row) == 12, "wrong endpoints.csv row width")
                        actual = (
                            parse_int(row[0], "endpoint case"),
                            row[1],
                            parse_int(row[2], "endpoint pair"),
                            parse_int(row[3], "endpoint sweep"),
                        )
                        expected = (case, start, raw_pair, sweep)
                        require(actual == expected,
                                "endpoints.csv order/coverage failure: "
                                f"{actual} != {expected}")
                        d0 = parse_quaternion(row[4:8], "endpoint d0")
                        d1 = parse_quaternion(row[8:12], "endpoint d1")
                        check_unit_norm(d0, 1e-12, f"raw d0 {actual}")
                        check_unit_norm(d1, 1e-12, f"raw d1 {actual}")
                        f0 = quaternion_multiply(d0, inverse_frame)
                        f1 = quaternion_multiply(d1, inverse_frame)
                        check_unit_norm(f0, 1e-10, f"framed row0 {actual}")
                        check_unit_norm(f1, 1e-10, f"framed row1 {actual}")
                        difference = subtract4(f0, f1)
                        data[case][start][local_pair][sweep_index] = (
                            f0, f1, difference
                        )
        finish_csv(reader, "endpoints.csv")
    return data


def mean_se2(vectors):
    vectors = list(vectors)
    n = len(vectors)
    require(n >= 2, "sample statistics require at least two vectors")
    require(all(len(vector) == 4 for vector in vectors), "wrong vector width")
    require(all(math.isfinite(value) for vector in vectors for value in vector),
            "non-finite sample vector")

    means = []
    se2 = []
    for coordinate in range(4):
        mean = math.fsum(vector[coordinate] for vector in vectors) / n
        deviations = math.fsum(
            (vector[coordinate] - mean) ** 2 for vector in vectors
        )
        variance_of_mean = deviations / (n * (n - 1))
        require(math.isfinite(mean) and math.isfinite(variance_of_mean),
                "non-finite sample statistic")
        require(variance_of_mean >= 0.0, "negative variance estimate")
        means.append(mean)
        se2.append(variance_of_mean)
    return {"mean": means, "se2": se2}


def combine_final_groups(cold, haar):
    mean = [
        math.fsum((cold["mean"][j], haar["mean"][j])) / 2.0
        for j in range(4)
    ]
    se2 = [
        math.fsum((cold["se2"][j], haar["se2"][j])) / 4.0
        for j in range(4)
    ]
    require(all(math.isfinite(value) for value in mean + se2),
            "non-finite final group statistic")
    return {"mean": mean, "se2": se2}


def norm4(vector) -> float:
    value = math.sqrt(squared_norm(vector))
    require(math.isfinite(value), "non-finite vector norm")
    return value


def aggregate_se(record) -> float:
    value = math.sqrt(math.fsum(record["se2"]))
    require(math.isfinite(value), "non-finite aggregate SE")
    return value


def gate(effect: float, aggregate: float) -> bool:
    require(math.isfinite(effect) and math.isfinite(aggregate)
            and effect >= 0.0 and aggregate >= 0.0,
            "invalid mixing gate inputs")
    if aggregate == 0.0:
        return effect == 0.0
    return effect <= 4.0 * aggregate


def mixing_record(effect: float, aggregate: float):
    return {
        "effect": effect,
        "aggregate_se": aggregate,
        "passed": gate(effect, aggregate),
    }


def variance_ratio(row0, row1, difference):
    denominator = math.fsum(row0["se2"] + row1["se2"])
    if denominator == 0.0:
        return None
    value = math.fsum(difference["se2"]) / denominator
    require(math.isfinite(value), "non-finite paired variance ratio")
    return value


def stable_moment_81(values) -> float:
    values = list(values)
    require(len(values) == 4
            and all(math.isfinite(value) and value >= 0.0 for value in values),
            "invalid lower proxies")
    scale = max(values)
    if scale == 0.0:
        return 0.0
    average_scaled_power = math.fsum(
        (value / scale) ** 81 for value in values
    ) / 4.0
    result = scale * average_scaled_power ** (1.0 / 81.0)
    require(math.isfinite(result), "non-finite 81st-moment proxy")
    return result


def reduce_case(case_index: int, case_data, outer_chain: int):
    start_checkpoint = {}
    records = {}
    for start in STARTS:
        for sweep_index, sweep in enumerate(CHECKPOINTS):
            for kind_index, kind in enumerate(KINDS):
                record = mean_se2(
                    case_data[start][pair][sweep_index][kind_index]
                    for pair in range(64)
                )
                records[(start, sweep, kind)] = record
                start_checkpoint[f"{start}-{sweep}-{kind}"] = record

    mixing_checks = {}
    for kind_index, kind in enumerate(KINDS):
        for start in STARTS:
            changes = []
            for pair in range(64):
                at100 = case_data[start][pair][0][kind_index]
                at200 = case_data[start][pair][1][kind_index]
                changes.append(subtract4(at200, at100))
            change_record = mean_se2(changes)
            effect = norm4(change_record["mean"])
            mixing_checks[f"{kind}-{start}-checkpoint"] = mixing_record(
                effect, aggregate_se(change_record)
            )

    for kind in KINDS:
        cold = records[("cold", 200, kind)]
        haar = records[("haar", 200, kind)]
        change = subtract4(cold["mean"], haar["mean"])
        independent = {
            "se2": [
                math.fsum((cold["se2"][j], haar["se2"][j]))
                for j in range(4)
            ]
        }
        mixing_checks[f"{kind}-cold-vs-haar-final"] = mixing_record(
            norm4(change), aggregate_se(independent)
        )

    require(len(mixing_checks) == 9, "internal mixing check count error")
    mixing_passed = all(
        check["passed"] for check in mixing_checks.values()
    )

    final = {
        kind: combine_final_groups(
            records[("cold", 200, kind)],
            records[("haar", 200, kind)],
        )
        for kind in KINDS
    }

    delta_norm = norm4(final["difference"]["mean"])
    paired_se = aggregate_se(final["difference"])
    independent_row_se = math.sqrt(math.fsum(
        final["row0"]["se2"] + final["row1"]["se2"]
    ))
    require(math.isfinite(independent_row_se),
            "non-finite independent-row aggregate SE")
    ratio = variance_ratio(
        final["row0"], final["row1"], final["difference"]
    )

    v0 = max(0.0, 1.0 - squared_norm(final["row0"]["mean"]))
    v1 = max(0.0, 1.0 - squared_norm(final["row1"]["mean"]))
    plugin_denominator = 2.0 * math.fsum((v0, v1))
    if plugin_denominator <= 0.0:
        plugin_bound = None
    else:
        plugin_bound = delta_norm * delta_norm / plugin_denominator
        require(math.isfinite(plugin_bound), "non-finite plug-in bound")

    if mixing_passed:
        lower_proxy = max(0.0, delta_norm - 3.0 * paired_se) ** 2 / 4.0
    else:
        lower_proxy = 0.0
    require(math.isfinite(lower_proxy), "non-finite empirical lower proxy")

    planning_pairs = None
    planning_eligible = False
    d0 = 2.0 / math.sqrt(79.0)
    if mixing_passed and delta_norm > d0:
        raw_requirement = 128.0 * (
            (3.0 * paired_se) / (0.8 * (delta_norm - d0))
        ) ** 2
        require(math.isfinite(raw_requirement),
                "non-finite planning requirement")
        rounded = 64 * math.ceil(raw_requirement / 64.0)
        planning_pairs = max(128, rounded)
        planning_eligible = planning_pairs <= 512

    return {
        "case": case_index,
        "outer_chain": outer_chain,
        "mixing_passed": mixing_passed,
        "mixing_checks": mixing_checks,
        "final": final,
        "start_checkpoint": start_checkpoint,
        "paired_difference_norm": delta_norm,
        "paired_aggregate_se": paired_se,
        "independent_row_aggregate_se": independent_row_se,
        "paired_to_independent_variance_ratio": ratio,
        "empirical_lower_proxy": lower_proxy,
        "plugin_variance_bound": plugin_bound,
        "planning_pairs": planning_pairs,
        "planning_eligible": planning_eligible,
    }


def reduce_directory(input_dir: Path):
    manifest_raw = read_bytes(input_dir / "manifest.json")
    manifest_hash = hashlib.sha256(manifest_raw).hexdigest()
    manifest = parse_manifest(manifest_raw)

    pins_raw = read_bytes(input_dir / "pins.csv")
    endpoints_raw = read_bytes(input_dir / "endpoints.csv")
    hashes = {
        "pins.csv": hashlib.sha256(pins_raw).hexdigest(),
        "endpoints.csv": hashlib.sha256(endpoints_raw).hexdigest(),
    }
    for name, digest in hashes.items():
        require(digest == manifest["sha256"][name],
                f"raw SHA-256 seal mismatch for {name}")

    z_sites, shell_sites = geometry_sites()
    pins = parse_pins(pins_raw, z_sites, shell_sites)
    frames = [
        construct_frame(pins[case]["z"])
        for case in range(4)
    ]
    inverse_frames = [
        quaternion_conjugate(frame)
        for frame in frames
    ]
    endpoints = parse_endpoints(endpoints_raw, inverse_frames)

    cases = [
        reduce_case(case_index, endpoints[case_index], OUTER[case_index]["chain"])
        for case_index in range(4)
    ]

    threshold = 1.0 / 79.0
    moment_proxy = stable_moment_81(
        case["empirical_lower_proxy"] for case in cases
    )
    chain_positive = {
        chain: any(
            case["outer_chain"] == chain
            and case["empirical_lower_proxy"] > threshold
            for case in cases
        )
        for chain in (0, 1)
    }
    positive_screen = (
        moment_proxy > threshold
        and chain_positive[0]
        and chain_positive[1]
    )
    planning_both = all(
        any(
            case["outer_chain"] == chain and case["planning_eligible"]
            for case in cases
        )
        for chain in (0, 1)
    )

    result = {
        "schema": SCHEMA,
        "input_manifest_sha256": manifest_hash,
        "input_hashes": hashes,
        "cases": cases,
        "decision": {
            "empirical_81st_moment_proxy": moment_proxy,
            "threshold": threshold,
            "positive_exploratory_screen": bool(positive_screen),
            "planning_eligible_both_chains": bool(planning_both),
            "qualification": QUALIFICATION,
        },
    }
    validate_finite_tree(result, "output")
    return result


def atomic_write_json(path: Path, value) -> None:
    text = json.dumps(
        value, indent=2, ensure_ascii=False, allow_nan=False
    ) + "\n"
    parent = path.parent
    descriptor = None
    temporary_name = None
    try:
        descriptor, temporary_name = tempfile.mkstemp(
            prefix=path.name + ".", suffix=".tmp", dir=str(parent)
        )
        with os.fdopen(descriptor, "w", encoding="utf-8", newline="\n") as handle:
            descriptor = None
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary_name, path)
        temporary_name = None
    finally:
        if descriptor is not None:
            os.close(descriptor)
        if temporary_name is not None:
            try:
                os.unlink(temporary_name)
            except FileNotFoundError:
                pass


def close_enough(actual, expected, tolerance=1e-12):
    return abs(actual - expected) <= tolerance


def vector_close(actual, expected, tolerance=1e-12):
    return all(
        close_enough(actual[index], expected[index], tolerance)
        for index in range(4)
    )


def fixture_unit_quaternion(token: int):
    values = (
        1.0 + 0.01 * (token % 5),
        0.02 * ((token // 5) % 7 - 3),
        0.02 * ((token // 35) % 11 - 5),
        0.02 * ((token // 385) % 13 - 6),
    )
    norm = math.sqrt(math.fsum(value * value for value in values))
    require(math.isfinite(norm) and norm > 0.0,
            "synthetic quaternion normalization failure")
    return tuple(value / norm for value in values)


def fixture_csv_bytes(header, rows):
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(header)
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8")


def fixture_framed_quaternion(case, start, local_pair, sweep_index, row):
    if start == "cold" and local_pair == 0 and sweep_index == 0:
        if row == 0:
            return (1.0, 0.0, 0.0, 0.0)
        return (0.0, 1.0, 0.0, 0.0)
    global_pair = local_pair + (64 if start == "haar" else 0)
    token = (
        1000000
        + case * 10000
        + global_pair * 20
        + sweep_index * 4
        + row
    )
    return fixture_unit_quaternion(token)


def expect_endpoint_rejection(raw, inverse_frames, message):
    try:
        parse_endpoints(raw, inverse_frames)
    except ReductionError:
        return
    raise ReductionError(message)


def run_synthetic_fixture_test() -> None:
    z_sites, shell_sites = geometry_sites()
    pin_header = [
        "case", "kind", "t", "x", "u", "v", "dir",
        "q0", "q1", "q2", "q3",
    ]
    pin_rows = []
    for case in range(4):
        ordinal = 0
        for kind, sites in (("z", z_sites), ("shell0", shell_sites)):
            for site in sites:
                for direction in range(4):
                    q = fixture_unit_quaternion(
                        1 + case * 100000 + ordinal
                    )
                    pin_rows.append([
                        case, kind, *site, direction, *q
                    ])
                    ordinal += 1
        require(ordinal == 5104, "synthetic pin coverage failure")
    require(len(pin_rows) == 5104 * 4,
            "synthetic four-case pin coverage failure")
    pins_raw = fixture_csv_bytes(pin_header, pin_rows)
    del pin_rows

    pins = parse_pins(pins_raw, z_sites, shell_sites)
    for case in range(4):
        require(len(pins[case]["z"]) == 5056,
                "synthetic z pin count failure")
        require(len(pins[case]["shell0"]) == 48,
                "synthetic shell0 pin count failure")
        require(len(pins[case]["shell1"]) == 48,
                "synthetic shell1 derivation failure")
        for key, q0 in pins[case]["shell0"].items():
            q1 = pins[case]["shell1"][key]
            if key == V_KEY:
                require(q1 == tuple(-value for value in q0),
                        "synthetic V negation failure")
            else:
                require(q1 == q0, "synthetic non-V shell negation failure")

    frames = [construct_frame(pins[case]["z"]) for case in range(4)]
    require(len(set(frames)) == 4, "synthetic frames are not distinct")
    inverse_frames = [quaternion_conjugate(frame) for frame in frames]

    endpoint_header = [
        "case", "start", "pair", "sweep",
        "d000", "d001", "d002", "d003",
        "d100", "d101", "d102", "d103",
    ]
    endpoint_rows = []
    for case in range(4):
        for start in STARTS:
            for local_pair in range(64):
                global_pair = local_pair + (64 if start == "haar" else 0)
                for sweep_index, sweep in enumerate(CHECKPOINTS):
                    f0 = fixture_framed_quaternion(
                        case, start, local_pair, sweep_index, 0
                    )
                    f1 = fixture_framed_quaternion(
                        case, start, local_pair, sweep_index, 1
                    )
                    d0 = quaternion_multiply(f0, frames[case])
                    d1 = quaternion_multiply(f1, frames[case])
                    endpoint_rows.append([
                        case, start, global_pair, sweep, *d0, *d1
                    ])
    require(len(endpoint_rows) == 1024,
            "synthetic endpoint coverage failure")
    endpoints_raw = fixture_csv_bytes(endpoint_header, endpoint_rows)
    del endpoint_rows

    parsed = parse_endpoints(endpoints_raw, inverse_frames)
    for case in range(4):
        for start in STARTS:
            for local_pair in range(64):
                for sweep_index in range(2):
                    actual = parsed[case][start][local_pair][sweep_index]
                    expected0 = fixture_framed_quaternion(
                        case, start, local_pair, sweep_index, 0
                    )
                    expected1 = fixture_framed_quaternion(
                        case, start, local_pair, sweep_index, 1
                    )
                    expected_difference = subtract4(expected0, expected1)
                    require(vector_close(actual[0], expected0, 1e-11),
                            "synthetic case-frame/global-pair row0 failure")
                    require(vector_close(actual[1], expected1, 1e-11),
                            "synthetic case-frame/global-pair row1 failure")
                    require(vector_close(
                        actual[2], expected_difference, 1e-11
                    ), "synthetic signed-difference failure")

    identity = (1.0, 0.0, 0.0, 0.0)
    i = (0.0, 1.0, 0.0, 0.0)
    expected_difference = subtract4(identity, i)
    opposite_difference = subtract4(i, identity)
    for case in range(4):
        control = parsed[case]["cold"][0][0]
        require(vector_close(control[0], identity, 1e-11),
                "synthetic per-case framing control failed")
        require(vector_close(control[1], i, 1e-11),
                "synthetic per-case framing control failed")
        require(vector_close(control[2], expected_difference, 1e-11),
                "F0-F1 sign control failed")
        require(not vector_close(control[2], opposite_difference, 1e-11),
                "signed difference is not distinguishable")

    for case in range(1, 4):
        # The raw control d0 is P_case. Applying case zero's inverse frame
        # must not reproduce identity; this distinguishes the case frames.
        wrong_case_f0 = quaternion_multiply(
            frames[case], inverse_frames[0]
        )
        require(not vector_close(wrong_case_f0, identity, 1e-11),
                "synthetic case frames cannot be distinguished")

    endpoint_lines = endpoints_raw.decode("utf-8").splitlines(keepends=True)
    require(len(endpoint_lines) == 1025,
            "synthetic endpoint line count failure")
    reordered_lines = list(endpoint_lines)
    reordered_lines[1], reordered_lines[2] = (
        reordered_lines[2], reordered_lines[1]
    )
    expect_endpoint_rejection(
        "".join(reordered_lines).encode("utf-8"),
        inverse_frames,
        "reordered synthetic endpoints were accepted",
    )
    expect_endpoint_rejection(
        "".join(endpoint_lines[:-1]).encode("utf-8"),
        inverse_frames,
        "missing synthetic endpoint was accepted",
    )

    manifest = {
        "geometry_sha256": "0" * 64,
        "source_sha256": "1" * 64,
        "library_sha256": "2" * 64,
        "host_source_sha256": "3" * 64,
        "geometry_source_sha256": "4" * 64,
        "geometry_files_sha256": {
            "synthetic-geometry": "5" * 64,
        },
        "dependency_sha256": {
            "synthetic-dependency": "6" * 64,
        },
        "schema": INPUT_SCHEMA,
        "beta": "2.3898",
        "cases": 4,
        "pairs": 128,
        "checkpoints": [100, 200],
        "mode": "scaled-maximal",
        "outer": [dict(entry) for entry in OUTER],
        "inner_seeds": list(INNER_SEEDS),
        "producer_checks": {
            "fixed_pins_unchanged": True,
            "norms_passed": True,
            "rejection_cap_hits": 0,
            "envelope_failures": 0,
        },
        "stage_a_gate": {
            "passed": True,
            "finite_control": 1.0,
        },
        "outer_seconds": 1.25,
        "inner_seconds": 2.5,
        "outer_trajectory_sha256": "7" * 64,
        "sha256": {
            "pins.csv": hashlib.sha256(pins_raw).hexdigest(),
            "endpoints.csv": hashlib.sha256(endpoints_raw).hexdigest(),
        },
        "wall_seconds": 3.75,
        "status": "complete",
    }
    manifest_raw = (
        json.dumps(manifest, indent=2, allow_nan=False) + "\n"
    ).encode("utf-8")
    parse_manifest(manifest_raw)

    # Exercise the complete directory reducer using only the synthetic bytes
    # constructed above; no real input data is consulted.
    with tempfile.TemporaryDirectory(prefix="glue6li-synthetic-") as temporary:
        input_dir = Path(temporary)
        (input_dir / "manifest.json").write_bytes(manifest_raw)
        (input_dir / "pins.csv").write_bytes(pins_raw)
        (input_dir / "endpoints.csv").write_bytes(endpoints_raw)
        result = reduce_directory(input_dir)

    require(result["schema"] == SCHEMA,
            "synthetic full-reducer schema failure")
    require([case["case"] for case in result["cases"]] == [0, 1, 2, 3],
            "synthetic full-reducer case coverage failure")
    require(result["input_hashes"]["pins.csv"]
            == hashlib.sha256(pins_raw).hexdigest(),
            "synthetic full-reducer pins digest failure")
    require(result["input_hashes"]["endpoints.csv"]
            == hashlib.sha256(endpoints_raw).hexdigest(),
            "synthetic full-reducer endpoints digest failure")


def run_self_tests() -> None:
    i = (0.0, 1.0, 0.0, 0.0)
    j = (0.0, 0.0, 1.0, 0.0)
    require(
        quaternion_multiply(i, j) == (0.0, 0.0, 0.0, -1.0),
        "native quaternion multiplication self-test failed",
    )
    require(
        quaternion_multiply(j, i) == (0.0, 0.0, 0.0, 1.0),
        "native quaternion multiplication self-test failed",
    )
    unit = (0.5, 0.5, 0.5, 0.5)
    product = quaternion_multiply(unit, quaternion_conjugate(unit))
    require(all(close_enough(product[k], (1.0, 0.0, 0.0, 0.0)[k])
                for k in range(4)),
            "quaternion conjugate inverse self-test failed")

    before = [(10.0, 0.0, 0.0, 0.0) for _ in range(4)]
    after = [
        (11.0, 0.0, 0.0, 0.0),
        (12.0, 0.0, 0.0, 0.0),
        (13.0, 0.0, 0.0, 0.0),
        (14.0, 0.0, 0.0, 0.0),
    ]
    paired_changes = [subtract4(after[k], before[k]) for k in range(4)]
    paired_stats = mean_se2(paired_changes)
    require(close_enough(paired_stats["mean"][0], 2.5),
            "paired mean self-test failed")
    require(close_enough(paired_stats["se2"][0], 5.0 / 12.0),
            "unbiased paired SE self-test failed")
    require(all(paired_stats["se2"][k] == 0.0 for k in (1, 2, 3)),
            "zero-coordinate SE self-test failed")

    row0_samples = [
        (1.0, 0.0, 0.0, 0.0),
        (-1.0, 0.0, 0.0, 0.0),
        (1.0, 0.0, 0.0, 0.0),
        (-1.0, 0.0, 0.0, 0.0),
    ]
    row1_samples = [
        (1.0, 0.0, 0.0, 0.0),
        (1.0, 0.0, 0.0, 0.0),
        (-1.0, 0.0, 0.0, 0.0),
        (-1.0, 0.0, 0.0, 0.0),
    ]
    difference_samples = [
        subtract4(row0_samples[k], row1_samples[k]) for k in range(4)
    ]
    row0_stats = mean_se2(row0_samples)
    row1_stats = mean_se2(row1_samples)
    difference_stats = mean_se2(difference_samples)
    cross_deviation_sum = math.fsum(
        row0_samples[k][0] * row1_samples[k][0] for k in range(4)
    )
    require(cross_deviation_sum == 0.0, "zero-covariance setup failed")
    require(close_enough(
        math.fsum(difference_stats["se2"]),
        math.fsum(row0_stats["se2"] + row1_stats["se2"]),
    ), "zero-covariance paired variance self-test failed")
    require(close_enough(
        variance_ratio(row0_stats, row1_stats, difference_stats), 1.0
    ), "zero-covariance variance-ratio self-test failed")

    require(gate(0.0, 0.0), "zero-SE/zero-effect gate self-test failed")
    require(not gate(1e-15, 0.0), "zero-SE/nonzero-effect gate self-test failed")
    require(gate(4.0, 1.0), "four-SE boundary gate self-test failed")
    require(not gate(4.0 + 1e-12, 1.0), "four-SE failure gate self-test failed")

    zero_record = {"mean": [0.0] * 4, "se2": [0.0] * 4}
    require(variance_ratio(zero_record, zero_record, zero_record) is None,
            "zero-denominator variance-ratio self-test failed")
    require(stable_moment_81([0.0, 0.0, 0.0, 0.0]) == 0.0,
            "all-zero moment self-test failed")
    require(close_enough(stable_moment_81([3.0, 3.0, 3.0, 3.0]), 3.0),
            "scaled moment self-test failed")

    run_synthetic_fixture_test()


def main(argv=None) -> int:
    arguments = list(sys.argv[1:] if argv is None else argv)
    if arguments == ["--self-test"]:
        try:
            run_self_tests()
        except Exception as exc:
            print(f"reader.py: self-test failed: {exc}", file=sys.stderr)
            return 1
        print("self-test passed")
        return 0

    if len(arguments) != 2:
        print("usage: reader.py INPUT_DIR OUTPUT_JSON | reader.py --self-test",
              file=sys.stderr)
        return 2

    input_dir = Path(arguments[0])
    output_path = Path(arguments[1])
    try:
        resolved_output = output_path.resolve(strict=False)
        for name in ("manifest.json", "pins.csv", "endpoints.csv"):
            require(resolved_output != (input_dir / name).resolve(strict=False),
                    "output must not overwrite an input file")
        result = reduce_directory(input_dir)
        atomic_write_json(output_path, result)
    except Exception as exc:
        print(f"reader.py: error: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
