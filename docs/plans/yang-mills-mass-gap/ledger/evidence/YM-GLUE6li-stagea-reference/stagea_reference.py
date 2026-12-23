#!/usr/bin/env python3
"""Independent Stage A GLUE6li geometry and paired endpoint reader.

This module uses only the prospective registration, the mathematical
plaquette definition, and the previously documented native group convention.
"""
import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path

UNIT = (1.0, 0.0, 0.0, 0.0)
MINUS_UNIT = (-1.0, 0.0, 0.0, 0.0)
D_LINK = (1, 0, 0, 0, 0)
FLIPPED_SHELL_LINK = (3, -1, 0, 0, 1)
FRAME_LINKS = ((1, 0, -1, 0, 2), (1, 0, -1, 0, 0), (2, 0, -1, 0, 2))
NEGATIVE_Z = frozenset({
    (2, -1, 0, -1, 1),
    (1, 0, 0, -1, 0),
    (2, -1, 0, -1, 2),
    (2, -1, -1, 0, 3),
})
PIN_HEADER = ["case", "kind", "t", "x", "u", "v", "dir", "q0", "q1", "q2", "q3"]
ENDPOINT_HEADER = [
    "case", "start", "pair", "sweep",
    "d000", "d001", "d002", "d003", "d100", "d101", "d102", "d103",
]
CHECKPOINTS = (100, 200)
PAIRS = 64
NORM_TOLERANCE = 1e-12


def require(condition, message):
    if not condition:
        raise ValueError(message)


def add_axis(site, axis, sign=1):
    return tuple(x + (sign if i == axis else 0) for i, x in enumerate(site))


def links(anchors):
    return frozenset(site + (direction,) for site in anchors for direction in range(4))


def plaquette(base, i, j):
    """A positive oriented ij square, expressed as (owned-link, orientation)."""
    return (
        (base + (i,), 1),
        (add_axis(base, i) + (j,), 1),
        (add_axis(base, j) + (i,), -1),
        (base + (j,), -1),
    )


def opposite_path(word, index):
    """Three directed links taking the free link's tail to its head."""
    ordered_rest = word[index + 1:] + word[:index]
    if word[index][1] == -1:
        return ordered_rest
    return tuple((key, -orientation) for key, orientation in reversed(ordered_rest))


def endpoints(key, sign):
    base, direction = key[:4], key[4]
    head = add_axis(base, direction)
    return (base, head) if sign == 1 else (head, base)


def check_path(edge, path):
    start, finish = endpoints(edge, 1)
    point = start
    for k, sign in path:
        a, b = endpoints(k, sign)
        require(a == point, "oriented staple discontinuity")
        point = b
    require(point == finish, "oriented staple endpoint")


def geometry():
    source_anchors = set(itertools.product(range(2), repeat=4))
    neighbor_anchors = set(itertools.product((2, 3), (-2, -1), range(2), range(2)))
    hidden_anchors = {a for a in neighbor_anchors if a[0] != 3 and a[1] != -2}
    shell_anchors = neighbor_anchors - hidden_anchors
    window_anchors = set(itertools.product(range(-2, 4), repeat=4))
    source, hidden, shell = map(links, (source_anchors, hidden_anchors, shell_anchors))
    free = source | hidden
    common = links(window_anchors - source_anchors - neighbor_anchors)

    require((len(source), len(hidden), len(free), len(shell), len(common)) ==
            (64, 16, 80, 48, 5056), "link inventory")
    require(len(free | shell | common) == 5184, "link partition")
    require(D_LINK in source and FLIPPED_SHELL_LINK in shell, "marked roles")
    require(set(FRAME_LINKS) <= common and NEGATIVE_Z <= common, "common pin roles")

    active = {}
    by_free = {link: [] for link in free}
    touched_source = set()
    touched_hidden = set()
    # Independent enumeration of oriented elementary squares, rather than
    # importing the registered incidence list or the producer's construction.
    for base in itertools.product(range(-3, 5), repeat=4):
        for i, j in itertools.combinations(range(4), 2):
            word = plaquette(base, i, j)
            keys = {key for key, _ in word}
            if not (keys & free):
                continue
            require(keys <= free | shell | common, "active square outside mask")
            square = base + (i, j)
            active[square] = word
            if keys & source:
                touched_source.add(square)
            if keys & hidden:
                touched_hidden.add(square)
            free_occurrences = [k for k, _ in word if k in free]
            classes = {(k[4], sum(k[:4]) % 2) for k in free_occurrences}
            require(len(classes) == len(free_occurrences), "same-class free square")
            for index, (key, _) in enumerate(word):
                if key in free:
                    path = opposite_path(word, index)
                    check_path(key, path)
                    by_free[key].append((square, path))
    require(len(active) == 248, "active plaquette count")
    require((len(touched_source), len(touched_hidden), len(touched_source & touched_hidden))
            == (192, 60, 4), "source-hidden square decomposition")
    for key, occurrences in by_free.items():
        require(len(occurrences) == 6, "free link active square count")
        partners = {k for _, path in occurrences for k, _ in path}
        require(len(partners) == 18 and key not in partners, "free staple partners")

    neg_targets = {
        (2, -1, 0, -1, 1): (2, -1, 0, -1, 1, 3),
        (1, 0, 0, -1, 0): (1, 0, 0, -1, 0, 3),
        (2, -1, 0, -1, 2): (2, -1, 0, -1, 2, 3),
        (2, -1, -1, 0, 3): (2, -1, -1, 0, 2, 3),
        FLIPPED_SHELL_LINK: (2, -1, 0, 0, 0, 1),
    }
    for key, target in neg_targets.items():
        got = {square for square, word in active.items() if key in {k for k, _ in word}}
        require(got == {target}, "unique center sign incidence")
    return {
        "free": tuple(sorted(free)),
        "shell": tuple(sorted(shell)),
        "z": tuple(sorted(common)),
        "active": dict(sorted(active.items())),
        "staples": {k: tuple(sorted(v)) for k, v in sorted(by_free.items())},
        "source_active_count": len(touched_source),
        "hidden_active_count": len(touched_hidden),
        "shared_active_count": len(touched_source & touched_hidden),
    }


def conjugate(q):
    return (q[0], -q[1], -q[2], -q[3])


def hamilton(q, r):
    a, b, c, d = q
    e, f, g, h = r
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g + c * e + d * f - b * h,
        a * h + d * e + b * g - c * f,
    )


def native(q, r):
    # Conjugation of the vector signs turns the GPU's negative-cross
    # convention into the Hamilton convention; use the inverse map after
    # multiplication. The map is a real-linear involution.
    return conjugate(hamilton(conjugate(q), conjugate(r)))


def explicit_negative_cross(q, r):
    a, b, c, d = q
    e, f, g, h = r
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e - c * h + d * g,
        a * g + c * e - d * f + b * h,
        a * h + d * e - b * g + c * f,
    )


def frame(common):
    left, middle, right = (common[k] for k in FRAME_LINKS)
    return native(native(conjugate(left), middle), right)


def in_frame(d, common):
    return native(d, conjugate(frame(common)))


def sha256(path):
    out = hashlib.sha256()
    with path.open("rb") as file:
        for part in iter(lambda: file.read(1 << 20), b""):
            out.update(part)
    return out.hexdigest()


def csv_rows(path, header):
    with path.open("r", newline="", encoding="utf-8") as file:
        reader = csv.DictReader(file)
        require(reader.fieldnames == header, f"{path.name}: header")
        for row in reader:
            require(None not in row and all(v is not None for v in row.values()),
                    f"{path.name}: row width")
            yield row


def integer(value):
    parsed = int(value)
    require(value == str(parsed), f"noncanonical integer {value!r}")
    return parsed


def link_key(row):
    return tuple(integer(row[k]) for k in ("t", "x", "u", "v", "dir"))


def quaternion(row, columns):
    result = tuple(float(row[k]) for k in columns)
    require(len(result) == 4 and all(math.isfinite(v) for v in result), "nonfinite quaternion")
    require(abs(math.fsum(v * v for v in result) - 1) <= NORM_TOLERANCE,
            "squared quaternion norm")
    return result


def validate_pins(rows, geometry_data, kind):
    expected = [(name, key) for name in ("z", "shell0")
                for key in geometry_data["z" if name == "z" else "shell"]]
    common, shell = {}, {}
    count = 0
    for row in rows:
        require(count < len(expected), "extra pin row")
        name, key = expected[count]
        require(integer(row["case"]) == 0 and row["kind"] == name and link_key(row) == key,
                "exact pin order or index")
        value = quaternion(row, ("q0", "q1", "q2", "q3"))
        if name == "z":
            wanted = MINUS_UNIT if kind == "benchmark" and key in NEGATIVE_Z else UNIT
            require(value == wanted, "synthetic common pin value")
            common[key] = value
        else:
            require(value == UNIT, "synthetic base shell value")
            shell[key] = value
        count += 1
    require(count == len(expected), "missing pin rows")
    require(shell[FLIPPED_SHELL_LINK] == UNIT, "shell flip base")
    shell1 = dict(shell)
    shell1[FLIPPED_SHELL_LINK] = tuple(-x for x in shell[FLIPPED_SHELL_LINK])
    require([k for k in shell if shell[k] != shell1[k]] == [FLIPPED_SHELL_LINK],
            "derived shell pair")
    require(frame(common) == UNIT, "synthetic common frame")
    return common


def validate_endpoints(rows, common, kind):
    exact_keys = [(pair, sweep) for pair in range(PAIRS) for sweep in CHECKPOINTS]
    out = {}
    count = 0
    for row in rows:
        require(count < len(exact_keys), "extra endpoint row")
        pair, sweep = exact_keys[count]
        start = "cold" if pair < PAIRS // 2 else "haar"
        require((integer(row["case"]), row["start"], integer(row["pair"]), integer(row["sweep"]))
                == (0, start, pair, sweep), "endpoint order or coverage")
        d0 = quaternion(row, ("d000", "d001", "d002", "d003"))
        d1 = quaternion(row, ("d100", "d101", "d102", "d103"))
        if kind == "zero":
            require(d0 == d1, "beta0 raw marked-link pair inequality")
        f0, f1 = in_frame(d0, common), in_frame(d1, common)
        if kind == "zero":
            require(f0 == f1, "beta0 framed pair inequality")
        out[(pair, sweep)] = f0, f1
        count += 1
    require(count == len(exact_keys), "missing endpoint rows")
    return out


def mean_and_se(values):
    n = len(values)
    require(n > 1, "mean requires multiple observations")
    mean = math.fsum(values) / n
    variance_of_mean = math.fsum((x - mean) ** 2 for x in values) / (n * (n - 1))
    return {"mean": mean, "se": math.sqrt(variance_of_mean)}


def covariance(samples, means):
    n = len(samples)
    return [
        [
            math.fsum((v[i] - means[i]) * (v[j] - means[j]) for v in samples) / (n - 1)
            for j in range(4)
        ]
        for i in range(4)
    ]


def summarize_vector(samples, haar_reference=False):
    means = [mean_and_se([v[i] for v in samples]) for i in range(4)]
    cov = covariance(samples, [m["mean"] for m in means])
    second = [
        [mean_and_se([v[i] * v[j] for v in samples]) for j in range(4)]
        for i in range(4)
    ]
    result = {
        "count": len(samples),
        "coordinates": means,
        "sample_covariance": cov,
        "second_moments": second,
        "trace_mean_variance": math.fsum(cov[i][i] for i in range(4)) / len(samples),
    }
    if haar_reference:
        result["haar_reference"] = {
            "coordinate_mean": [0] * 4,
            "second_moments": [[0.25 if i == j else 0 for j in range(4)] for i in range(4)],
        }
    return result


def summarize_endpoints(data, kind):
    out = []
    groups = [
        ("cold", range(PAIRS // 2)),
        ("haar", range(PAIRS // 2, PAIRS)),
        ("pooled_starts", range(PAIRS)),
    ]
    for sweep in CHECKPOINTS:
        for start, indices in groups:
            row0 = [data[(pair, sweep)][0] for pair in indices]
            row1 = [data[(pair, sweep)][1] for pair in indices]
            difference = [tuple(a - b for a, b in zip(x, y)) for x, y in zip(row0, row1)]
            s0 = summarize_vector(row0, haar_reference=(kind == "zero"))
            s1 = summarize_vector(row1, haar_reference=(kind == "zero"))
            sd = summarize_vector(difference)
            denominator = s0["trace_mean_variance"] + s1["trace_mean_variance"]
            numerator = sd["trace_mean_variance"]
            out.append({
                "sweep": sweep,
                "start": start,
                "pairs": len(row0),
                "row0": s0,
                "row1": s1,
                "difference": sd,
                "paired_trace_variance_ratio": numerator / denominator if denominator > 0 else None,
                "identical_framed_endpoints": sum(x == y for x, y in zip(row0, row1)),
            })
    return out


def compact_links(shape):
    return tuple(sorted({key for word in shape["active"].values() for key, _ in word}))


def ordered_staples(shape, key):
    anchor, mu = key[:4], key[4]
    result = {}
    for square, path in shape["staples"][key]:
        nu = next(direction for direction in square[4:] if direction != mu)
        if square[:4] == anchor:
            forward = True
            expected_path = (
                (anchor + (nu,), 1),
                (add_axis(anchor, nu) + (mu,), 1),
                (add_axis(anchor, mu) + (nu,), -1),
            )
        else:
            forward = False
            back = add_axis(anchor, nu, -1)
            require(square[:4] == back, "negative staple base")
            expected_path = (
                (back + (nu,), -1),
                (back + (mu,), 1),
                (add_axis(back, mu) + (nu,), 1),
            )
        require(path == expected_path, "path orientation against incidence")
        result[(nu, 0 if forward else 1)] = tuple(k for k, _ in path)
    require(len(result) == 6, "six oriented paths")
    return tuple(k for key in sorted(result) for k in result[key])


def expected_geometry_tokens(shape):
    compact = compact_links(shape)
    ids = {key: i for i, key in enumerate(compact)}
    categories = {key: i for i, name in enumerate(("free", "z", "shell"))
                  for key in shape[name]}
    expect = [
        ["GLUE6LI1", len(compact), len(shape["free"]), len(shape["active"]),
         ids[D_LINK], ids[FLIPPED_SHELL_LINK]]
    ]
    expect.extend([ids[k], *k, categories[k]] for k in compact)
    for mu in range(4):
        for parity in range(2):
            targets = [k for k in shape["free"] if k[4] == mu and sum(k[:4]) % 2 == parity]
            require(len(targets) == 10, "direction-parity class size")
            expect.append(["STAGE", 2 * mu + parity, mu, parity, len(targets)])
            for k in targets:
                expect.append([ids[k], *(ids[x] for x in ordered_staples(shape, k))])
    expect.append(["PLAQUETTES", len(shape["active"])])
    expect.extend([*square, *(ids[k] for k, _ in word)]
                  for square, word in shape["active"].items())
    expect.append(["END"])
    return [list(map(str, row)) for row in expect]


def validate_geometry_tokens(actual, shape):
    expected = expected_geometry_tokens(shape)
    require(len(actual) == len(expected), "geometry record count")
    for i, (observed, expect) in enumerate(zip(actual, expected)):
        require(observed == expect, f"geometry record mismatch at line {i + 1}")


def validate_pin_keys(rows, shape):
    expected = [(name, key) for name in ("z", "shell0")
                for key in shape["z" if name == "z" else "shell"]]
    count = 0
    for row in rows:
        require(count < len(expected), "excess pin key")
        require((row["kind"], link_key(row)) == expected[count], "pin key order or coverage")
        count += 1
    require(count == len(expected), "missing pin key")


def row_dict(header, values):
    require(len(header) == len(values), "internal fixture width")
    return dict(zip(header, map(str, values)))


def fabricated_pins(geometry_data, kind):
    return [
        row_dict(PIN_HEADER, (0, name, *key, *(
            MINUS_UNIT if name == "z" and kind == "benchmark" and key in NEGATIVE_Z else UNIT
        )))
        for name in ("z", "shell0")
        for key in geometry_data["z" if name == "z" else "shell"]
    ]


def fabricated_endpoints():
    basis = tuple(tuple(float(i == j) for i in range(4)) for j in range(4))
    signed_basis = (*basis, *(tuple(-x for x in q) for q in basis))
    return [
        row_dict(ENDPOINT_HEADER, (
            0, "cold" if pair < PAIRS // 2 else "haar", pair, sweep,
            *signed_basis[pair % 8], *signed_basis[pair % 8],
        ))
        for pair in range(PAIRS) for sweep in CHECKPOINTS
    ]


def expect_rejection(function, description):
    try:
        function()
    except ValueError:
        return
    raise ValueError(f"malformed fixture accepted: {description}")


def controls():
    shape = geometry()
    basis = tuple(tuple(float(i == j) for i in range(4)) for j in range(4))
    for q in basis:
        for r in basis:
            require(native(q, r) == explicit_negative_cross(q, r),
                    "native negative-cross basis product")
            require(conjugate(explicit_negative_cross(q, r)) ==
                    hamilton(conjugate(q), conjugate(r)), "native-Hamilton correspondence")
    require(native(basis[1], basis[2]) == (0.0, 0.0, 0.0, -1.0), "native i*j=-k")
    require(native(basis[2], basis[1]) == basis[3], "native j*i=k")
    explicit_frame = {FRAME_LINKS[0]: UNIT, FRAME_LINKS[1]: basis[2], FRAME_LINKS[2]: UNIT}
    require(frame(explicit_frame) == basis[2], "frame fixture")
    require(in_frame(basis[1], explicit_frame) == basis[3], "native i*j^-1=k")

    pins = fabricated_pins(shape, "zero")
    common = validate_pins(pins, shape, "zero")
    validate_pins(fabricated_pins(shape, "benchmark"), shape, "benchmark")
    payload = fabricated_endpoints()
    read = validate_endpoints(payload, common, "zero")
    report = summarize_endpoints(read, "zero")
    for group in report:
        require(group["identical_framed_endpoints"] == group["pairs"], "fixture exact pairs")
        require(group["paired_trace_variance_ratio"] == 0, "fixture paired variance")
        for name in ("row0", "row1"):
            require(all(item["mean"] == 0 for item in group[name]["coordinates"]), "fixture mean")
            for i in range(4):
                for j in range(4):
                    require(group[name]["second_moments"][i][j]["mean"] == (0.25 if i == j else 0),
                            "fixture Haar second moments")

    pin_wrong_key = [dict(row) for row in pins]
    pin_wrong_key[0]["dir"] = str((int(pin_wrong_key[0]["dir"]) + 1) % 4)
    expect_rejection(lambda: validate_pins(pin_wrong_key, shape, "zero"), "pin key")
    pin_wrong_sign = [dict(row) for row in pins]
    pin_wrong_sign[0]["q0"] = "-1.0"
    expect_rejection(lambda: validate_pins(pin_wrong_sign, shape, "zero"), "pin sign")
    expect_rejection(lambda: validate_endpoints(payload[:-1], common, "zero"), "missing endpoint")
    expect_rejection(lambda: validate_endpoints([payload[1], *payload[1:]], common, "zero"),
                     "duplicate checkpoint")
    wrong = [dict(row) for row in payload]
    wrong[0]["d100"] = "-1.0"
    expect_rejection(lambda: validate_endpoints(wrong, common, "zero"), "exact pair inequality")
    wrong = [dict(row) for row in payload]
    wrong[0]["d000"] = "nan"
    expect_rejection(lambda: validate_endpoints(wrong, common, "zero"), "nonfinite quaternion")
    wrong = [dict(row) for row in payload]
    wrong[0]["d000"] = "0.9"
    expect_rejection(lambda: validate_endpoints(wrong, common, "zero"), "nonunit quaternion")
    wrong = [dict(row) for row in payload]
    wrong[0]["start"] = "haar"
    expect_rejection(lambda: validate_endpoints(wrong, common, "zero"), "start order")
    tokens = expected_geometry_tokens(shape)
    validate_geometry_tokens(tokens, shape)
    malformed_geometry = [list(row) for row in tokens]
    malformed_geometry[1][0] = str(int(malformed_geometry[1][0]) + 1)
    expect_rejection(lambda: validate_geometry_tokens(malformed_geometry, shape), "geometry ID")
    malformed_geometry = [list(row) for row in tokens]
    stage_header = next(i for i, row in enumerate(tokens) if row[0] == "STAGE")
    malformed_geometry[stage_header + 1][1], malformed_geometry[stage_header + 1][2] = (
        malformed_geometry[stage_header + 1][2], malformed_geometry[stage_header + 1][1]
    )
    expect_rejection(lambda: validate_geometry_tokens(malformed_geometry, shape), "staple order")
    return {"controls": "PASS", "native_basis_pairs": 16, "malformed_payload_cases": 10}


def json_object(path):
    def without_duplicates(items):
        result = {}
        for key, value in items:
            require(key not in result, f"duplicate JSON key {key}")
            result[key] = value
        return result

    def bad_constant(value):
        raise ValueError(f"nonfinite JSON constant {value}")

    return json.loads(path.read_text(encoding="utf-8"),
                      object_pairs_hook=without_duplicates, parse_constant=bad_constant)


def exact(actual, expected, description):
    require(type(actual) is type(expected), f"{description}: type")
    if isinstance(expected, dict):
        require(actual.keys() == expected.keys(), f"{description}: keys")
        for k in expected:
            exact(actual[k], expected[k], f"{description}.{k}")
    elif isinstance(expected, list):
        require(len(actual) == len(expected), f"{description}: length")
        for i, (a, b) in enumerate(zip(actual, expected)):
            exact(a, b, f"{description}[{i}]")
    else:
        require(actual == expected, f"{description}: value")


def digest_string(value):
    require(isinstance(value, str) and len(value) == 64 and
            all(c in "0123456789abcdef" for c in value), "noncanonical SHA256")
    return value


def geometry_input(directory, expected_digest):
    shape = geometry()
    compact = compact_links(shape)
    ids = {key: i for i, key in enumerate(compact)}
    files = {name: sha256(directory / name)
             for name in ("geometry.txt", "geometry.json", "pin_keys.csv")}
    require(files["geometry.txt"] == digest_string(expected_digest), "geometry text seal")
    actual = [line.split() for line in (directory / "geometry.txt").read_text().splitlines()]
    validate_geometry_tokens(actual, shape)
    validate_pin_keys(csv_rows(directory / "pin_keys.csv", ["kind", "t", "x", "u", "v", "dir"]),
                      shape)
    metadata = {
        "schema": "GLUE6LI1",
        "state_links": len(compact),
        "free_links": len(shape["free"]),
        "compact_pins": len(set(compact) & set(shape["z"])),
        "compact_shell": len(set(compact) & set(shape["shell"])),
        "full_pins": len(shape["z"]),
        "full_shell": len(shape["shell"]),
        "plaquettes": len(shape["active"]),
        "class_counts": [10] * 8,
        "D_id": ids[D_LINK], "V_id": ids[FLIPPED_SHELL_LINK],
        "D_key": list(D_LINK), "V_key": list(FLIPPED_SHELL_LINK),
    }
    exact(json_object(directory / "geometry.json"), metadata, "geometry metadata")
    return shape, {"status": "complete", "geometry_files_sha256": files, "geometry": metadata,
                   "oriented_staples": 480, "partner_slots": 1440,
                   "source_active": shape["source_active_count"],
                   "hidden_active": shape["hidden_active_count"],
                   "shared_active": shape["shared_active_count"]}


DEPENDENCY_VALUES = {
    "ddfd0492994836dbbce1676e81ea96e3662904581db131564bca6f33728db29c",
    "fc7156d45ae59b13b176b74103b41563ed0d63fbce58b58cc69e02d1b85e8862",
}
SHARED_MANIFEST_KEYS = {
    "geometry_sha256", "source_sha256", "library_sha256", "host_source_sha256",
    "geometry_source_sha256", "geometry_files_sha256", "dependency_sha256",
    "sha256", "wall_seconds", "status",
}


def manifest_input(args, shape_receipt, additional_fields, filename_keys):
    path = args.directory / "manifest.json"
    seal = sha256(path)
    require(seal == digest_string(args.manifest_sha256), "manifest seal")
    require(not (args.directory / "failure.json").exists(), "failure record present")
    data = json_object(path)
    require(data.keys() == SHARED_MANIFEST_KEYS | set(additional_fields), "manifest keys")
    for key, value in additional_fields.items():
        exact(data[key], value, f"manifest.{key}")
    for key in ("source_sha256", "library_sha256", "host_source_sha256", "geometry_source_sha256"):
        require(digest_string(data[key]) == digest_string(getattr(args, key)), f"manifest {key}")
    require(data["geometry_sha256"] == digest_string(args.geometry_sha256), "manifest geometry")
    exact(data["geometry_files_sha256"], shape_receipt["geometry_files_sha256"], "geometry files")
    deps = data["dependency_sha256"]
    require(type(deps) is dict and len(deps) == len(DEPENDENCY_VALUES), "dependency count")
    require({digest_string(v) for v in deps.values()} == DEPENDENCY_VALUES, "dependency seals")
    seals = {name: sha256(args.directory / name) for name in filename_keys}
    exact(data["sha256"], seals, "raw seals")
    exact(data["status"], "complete", "manifest status")
    timing = data["wall_seconds"]
    require(type(timing) in (int, float) and math.isfinite(timing) and 0 < timing <= 60,
            "registered wall cap")
    return data, {"manifest_sha256": seal, "sha256": seals,
                  "producer_log_sha256": sha256(args.directory / "producer.log")}


def synthetic_input(args):
    shape, geometry_receipt = geometry_input(args.geometry_dir, args.geometry_sha256)
    expected = {
        "schema": "GLUE6LI-paired-synthetic-v1", "case": args.kind,
        "beta": "0" if args.kind == "zero" else "2.3898",
        "cases": 1, "pairs": PAIRS, "checkpoints": list(CHECKPOINTS),
        "mode": "scaled-maximal", "seed": 7326061000 if args.kind == "zero" else 7326061001,
        "producer_checks": {
            "fixed_pins_unchanged": True,
            "norms_passed": True,
            "rejection_cap_hits": 0,
            "envelope_failures": 0,
        },
        "beta0_free_pairs_equal": True if args.kind == "zero" else None,
    }
    manifest, receipt = manifest_input(args, geometry_receipt, expected, ("pins.csv", "endpoints.csv"))
    common = validate_pins(csv_rows(args.directory / "pins.csv", PIN_HEADER), shape, args.kind)
    read = validate_endpoints(csv_rows(args.directory / "endpoints.csv", ENDPOINT_HEADER),
                              common, args.kind)
    return {
        "status": "PASS", "case": args.kind, "wall_seconds": manifest["wall_seconds"],
        **receipt,
        "geometry": geometry_receipt,
        "pins_rows": len(shape["z"]) + len(shape["shell"]),
        "endpoints_rows": len(read),
        "raw_marked_pair_equality_enforced": args.kind == "zero",
        "all_free_pair_equality_producer_flag": manifest["beta0_free_pairs_equal"],
        "groups": summarize_endpoints(read, args.kind),
    }


def outer_input(args):
    _, geometry_receipt = geometry_input(args.geometry_dir, args.geometry_sha256)
    expected = {
        "schema": "GLUE6LI-outer-timing-v1", "beta": "2.3898",
        "side": 16, "rounds": 10, "seed": 7326061002,
    }
    manifest, receipt = manifest_input(args, geometry_receipt, expected, ("trajectory.csv",))
    rows = list(csv_rows(args.directory / "trajectory.csv",
                         ["chain", "round", "seed", "plaquette", "save_case"]))
    require(len(rows) == 1, "outer timing trajectory row count")
    row = rows[0]
    require(tuple(integer(row[key]) for key in ("chain", "round", "seed", "save_case"))
            == (0, 10, 7326061002, -1), "outer timing only")
    plaquette_scalar = float(row["plaquette"])
    require(math.isfinite(plaquette_scalar) and -1 <= plaquette_scalar <= 1,
            "outer plaquette range")
    return {
        "status": "PASS", "case": "outer-probe", "wall_seconds": manifest["wall_seconds"],
        "plaquette": plaquette_scalar, **receipt,
        "geometry": geometry_receipt,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("controls")
    geom = commands.add_parser("geometry")
    geom.add_argument("directory", type=Path)
    geom.add_argument("geometry_sha256")
    synthetic = commands.add_parser("synthetic")
    synthetic.add_argument("kind", choices=("zero", "benchmark"))
    outer = commands.add_parser("outer")
    for command in (synthetic, outer):
        command.add_argument("directory", type=Path)
        command.add_argument("--geometry-dir", type=Path, required=True)
        for option in ("geometry", "manifest", "source", "library", "host-source", "geometry-source"):
            command.add_argument(f"--{option}-sha256", required=True)
    args = parser.parse_args()
    if args.command == "controls":
        report = controls()
    elif args.command == "geometry":
        _, report = geometry_input(args.directory, args.geometry_sha256)
    elif args.command == "synthetic":
        report = synthetic_input(args)
    else:
        report = outer_input(args)
    print(json.dumps(report, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
