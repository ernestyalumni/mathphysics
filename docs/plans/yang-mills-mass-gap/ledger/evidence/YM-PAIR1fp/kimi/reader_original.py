import csv
import hashlib
import io
import json
import math
import sys


HEADER = [
    "cell",
    "chain",
    "root",
    "checkpoint",
    "u",
    "S_eq0",
    "S_eq1",
    "S_reset00",
    "S_reset01",
    "S_reset10",
    "S_reset11",
    "C_eq0",
    "C_eq1",
    "C_reset0",
    "C_reset1",
    "H_middle_attempts",
    "H_middle_max",
    "H_endpoint_attempts",
    "H_endpoint_max",
    "H_vmf_max",
    "H_ambiguous",
    "H_cap_fail",
    "outer_plaquette",
    "H_field_error_max",
    "H_logZ_width_max",
]

COMPONENTS = ("L_C", "U_C", "L_S", "U_S", "V_a")
PLUGIN_FIELDS = (
    "E_L",
    "E_U",
    "delta",
    "V_L",
    "V_U",
    "ratio_lower",
    "ratio_upper",
)

FORK_FIELDS = (
    "S_eq0",
    "S_eq1",
    "S_reset00",
    "S_reset01",
    "S_reset10",
    "S_reset11",
    "C_eq0",
    "C_eq1",
    "C_reset0",
    "C_reset1",
)

H_COUNTER_FIELDS = (
    "H_middle_attempts",
    "H_middle_max",
    "H_endpoint_attempts",
    "H_endpoint_max",
    "H_vmf_max",
    "H_ambiguous",
    "H_cap_fail",
)

H_DIAGNOSTIC_FIELDS = H_COUNTER_FIELDS + (
    "H_field_error_max",
    "H_logZ_width_max",
)

INTEGER_FIELDS = frozenset(
    ("chain", "root", "checkpoint") + H_COUNTER_FIELDS
)
FLOAT_FIELDS = frozenset(
    ("u",)
    + FORK_FIELDS
    + ("outer_plaquette", "H_field_error_max", "H_logZ_width_max")
)

TRUE_RANGES = (
    (0.0, 1.0),  # L_C
    (0.0, 4.0),  # U_C
    (0.0, 1.0),  # L_S
    (0.0, 4.0),  # U_S
    (0.0, 1.0),  # V_a
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def parse_data_row(fields, cell):
    values = {"cell": fields[0]}

    for index, name in enumerate(HEADER[1:], start=1):
        text = fields[index]
        if name in INTEGER_FIELDS:
            try:
                values[name] = int(text, 10)
            except ValueError:
                raise ValueError(f"{name}: expected an integer") from None
        elif name in FLOAT_FIELDS:
            try:
                value = float(text)
            except ValueError:
                raise ValueError(f"{name}: expected a number") from None
            require(math.isfinite(value), f"{name}: must be finite")
            values[name] = value
        else:
            raise AssertionError(f"unhandled column {name}")

    for name in ("u",) + FORK_FIELDS + ("outer_plaquette",):
        require(
            -1.0 <= values[name] <= 1.0,
            f"{name}: must lie in [-1, 1]",
        )

    require(
        32 <= values["H_middle_attempts"] <= 4096,
        "H_middle_attempts: outside 32..4096",
    )
    require(
        1 <= values["H_middle_max"] <= 128,
        "H_middle_max: outside 1..128",
    )
    require(
        64 <= values["H_endpoint_attempts"] <= 512,
        "H_endpoint_attempts: outside 64..512",
    )
    require(
        1 <= values["H_endpoint_max"] <= 8,
        "H_endpoint_max: outside 1..8",
    )
    require(
        1 <= values["H_vmf_max"] <= 4096,
        "H_vmf_max: outside 1..4096",
    )
    require(values["H_ambiguous"] == 0, "H_ambiguous: must be zero")
    require(values["H_cap_fail"] == 0, "H_cap_fail: must be zero")
    require(
        0.0 <= values["H_field_error_max"] <= 2.0 ** -30,
        "H_field_error_max: outside [0, 2^-30]",
    )
    require(
        values["H_logZ_width_max"] >= 0.0,
        "H_logZ_width_max: must be nonnegative",
    )

    if cell == "haar":
        require(
            values["H_middle_attempts"] == 32
            and values["H_middle_max"] == 1
            and values["H_endpoint_attempts"] == 64
            and values["H_endpoint_max"] == 1,
            "haar: middle/endpoint attempts and maxima must be 32,1,64,1",
        )

    return values


def read_and_validate(raw_bytes):
    try:
        text = raw_bytes.decode("utf-8")
    except UnicodeDecodeError:
        raise ValueError("input is not valid UTF-8") from None

    try:
        records = list(
            csv.reader(io.StringIO(text, newline=""), strict=True)
        )
    except csv.Error as exc:
        raise ValueError(f"CSV error: {exc}") from None

    require(len(records) >= 3, "input must contain a header, data, and END row")
    require(records[0] == HEADER, "CSV header does not match exactly")

    end_row = records[-1]
    data_rows = records[1:-1]
    require(len(data_rows) > 0, "input contains no data rows")
    require(
        end_row == ["# END", str(len(data_rows))],
        "final row must be exactly '# END,<data row count>'",
    )

    for fields in data_rows:
        require(
            len(fields) == len(HEADER),
            "every data row must have exactly 25 fields",
        )

    cell = data_rows[0][0]
    require(cell in ("haar", "benchmark"), "cell must be haar or benchmark")

    if cell == "haar":
        checkpoints = (1,)
    else:
        checkpoints = (16, 64, 128)

    expected_count = 64 * len(checkpoints)
    require(
        len(data_rows) == expected_count,
        f"{cell}: expected {expected_count} data rows",
    )

    expected_order = [
        (checkpoint, chain, root)
        for checkpoint in checkpoints
        for chain in range(4)
        for root in range(16)
    ]

    grouped = {checkpoint: [] for checkpoint in checkpoints}

    for fields, (checkpoint, chain, root) in zip(data_rows, expected_order):
        require(fields[0] == cell, "cell changes within the input")
        row = parse_data_row(fields, cell)
        require(
            (row["checkpoint"], row["chain"], row["root"])
            == (checkpoint, chain, root),
            "rows are not checkpoint-major with chain 0..3 and root 0..15",
        )
        grouped[checkpoint].append(row)

    if cell == "benchmark":
        invariant_fields = ("u", "outer_plaquette") + H_DIAGNOSTIC_FIELDS
        baseline = grouped[16]
        for checkpoint in (64, 128):
            for index, row in enumerate(grouped[checkpoint]):
                base = baseline[index]
                for name in invariant_fields:
                    require(
                        row[name] == base[name],
                        f"benchmark: {name} changes across checkpoints "
                        f"for chain {base['chain']} root {base['root']}",
                    )

    return cell, checkpoints, grouped, len(data_rows)


def root_components(row):
    u = row["u"]

    l_c = (row["C_eq0"] - row["C_eq1"]) ** 2 / 2.0
    u_c = (u - row["C_reset0"]) * (u - row["C_reset1"])

    l_s = (row["S_eq0"] - row["S_eq1"]) ** 2 / 2.0
    u_s = (u - row["S_reset00"]) * (u - row["S_reset01"])

    v_a = (
        (row["S_reset00"] - row["S_reset10"])
        * (row["S_reset01"] - row["S_reset11"])
        / 2.0
    )

    return [l_c, u_c, l_s, u_s, v_a]


def vector_mean(vectors):
    require(len(vectors) > 0, "cannot take an empty mean")
    count = len(vectors)
    return [
        math.fsum(vector[index] for vector in vectors) / count
        for index in range(5)
    ]


def component_dict(vector):
    return {name: vector[index] for index, name in enumerate(COMPONENTS)}


def finish_plugin(e_l, e_u, delta, v_a_lo, v_a_hi):
    result = {
        "E_L": e_l,
        "E_U": e_u,
        "delta": delta,
        "V_L": None,
        "V_U": None,
        "ratio_lower": None,
        "ratio_upper": None,
    }

    e_valid = e_l is not None and e_u is not None
    if e_valid and e_l > e_u:
        e_l = None
        e_u = None
        e_valid = False
        result["E_L"] = None
        result["E_U"] = None

    v_l = None
    v_u = None
    v_valid = False

    if (
        e_valid
        and delta is not None
        and delta >= 0.0
        and v_a_lo is not None
        and v_a_hi is not None
        and v_a_lo >= 0.0
        and v_a_hi >= 0.0
    ):
        try:
            root_delta = math.sqrt(delta)
            root_lo = math.sqrt(v_a_lo)
            root_hi = math.sqrt(v_a_hi)
        except ValueError:
            pass
        else:
            candidate_l = max(0.0, root_lo - root_delta) ** 2
            candidate_u = min(e_u, (root_hi + root_delta) ** 2)
            if candidate_l <= candidate_u:
                v_l = candidate_l
                v_u = candidate_u
                v_valid = True
                result["V_L"] = v_l
                result["V_U"] = v_u

    if v_valid:
        if e_u > 0.0 and (e_l > 0.0 or v_l > 0.0):
            result["ratio_lower"] = v_l / e_u
        if e_l > 0.0:
            result["ratio_upper"] = min(1.0, v_u / e_l)

    return result


def point_plugin(mean):
    l_c, u_c, l_s, u_s, v_a = mean
    e_l = max(0.0, l_c - u_s)
    e_u = min(1.0, u_c - l_s)
    delta = u_s - l_s
    return finish_plugin(e_l, e_u, delta, v_a, v_a)


def jackknife_se(values):
    require(len(values) == 16, "jackknife requires 16 delete estimates")

    # Avoid spurious nonzero roundoff for exactly constant estimates.
    if all(value == values[0] for value in values):
        return 0.0

    mean_delete = math.fsum(values) / 16.0
    squared_sum = math.fsum(
        (value - mean_delete) ** 2 for value in values
    )
    return math.sqrt((15.0 / 16.0) * squared_sum)


def display_plugin(mean, standard_errors):
    intervals = []
    for index in range(5):
        se = standard_errors[index]
        if se is None:
            intervals.append(None)
            continue

        radius = 3.0 * se
        lower = max(mean[index] - radius, TRUE_RANGES[index][0])
        upper = min(mean[index] + radius, TRUE_RANGES[index][1])
        intervals.append((lower, upper) if lower <= upper else None)

    def endpoint(index, upper=False):
        interval = intervals[index]
        if interval is None:
            return None
        return interval[1 if upper else 0]

    l_c_lo = endpoint(0)
    u_c_hi = endpoint(1, upper=True)
    l_s_lo = endpoint(2)
    u_s_hi = endpoint(3, upper=True)
    v_a_lo = endpoint(4)
    v_a_hi = endpoint(4, upper=True)

    if l_c_lo is None or u_s_hi is None:
        e_l = None
    else:
        e_l = max(0.0, l_c_lo - u_s_hi)

    if u_c_hi is None or l_s_lo is None:
        e_u = None
    else:
        e_u = min(1.0, u_c_hi - l_s_lo)

    if u_s_hi is None or l_s_lo is None:
        delta = None
    else:
        delta = u_s_hi - l_s_lo

    return finish_plugin(e_l, e_u, delta, v_a_lo, v_a_hi)


def checkpoint_decision(cell, checkpoint, mean, display):
    if cell == "haar":
        targets = (0.25, 0.25, 0.25, 0.25, 0.0)
        widths = (2.0, 8.0, 2.0, 8.0, 4.0)
        scale = math.sqrt(math.log(10000.0) / 128.0)
        passed = all(
            abs(mean[index] - targets[index]) <= widths[index] * scale
            for index in range(5)
        )
        return "HAAR_PASS" if passed else "HAAR_FAIL"

    if checkpoint == 16:
        return "UNRESOLVED"

    # Checkpoints 64 and 128 use the auxiliary three-SE display rule.
    e_l = display["E_L"]
    v_l = display["V_L"]
    if e_l is not None and v_l is not None and e_l > 0.0 and v_l > 0.0:
        return "PROMISING_AUXILIARY"
    return "UNRESOLVED"


def build_checkpoint(cell, checkpoint, rows):
    vectors = [root_components(row) for row in rows]
    require(len(vectors) == 64, "each checkpoint must have 64 roots")

    mean = vector_mean(vectors)

    chain_means = []
    for chain in range(4):
        chain_vectors = vectors[chain * 16 : (chain + 1) * 16]
        chain_means.append(component_dict(vector_mean(chain_vectors)))

    deviations = [
        [vector[index] - mean[index] for index in range(5)]
        for vector in vectors
    ]
    covariance = [
        [
            math.fsum(
                deviation[i] * deviation[j] for deviation in deviations
            )
            / 63.0
            for j in range(5)
        ]
        for i in range(5)
    ]

    delete_means = []
    for chain in range(4):
        for block in range(4):
            first = chain * 16 + block * 4
            remaining = vectors[:first] + vectors[first + 4 :]
            require(len(remaining) == 60, "delete block must leave 60 roots")
            delete_means.append(vector_mean(remaining))

    se_values = [
        jackknife_se([deleted[index] for deleted in delete_means])
        for index in range(5)
    ]

    full_plugin = point_plugin(mean)
    delete_plugins = [point_plugin(deleted) for deleted in delete_means]

    plugin_se = {}
    for field in PLUGIN_FIELDS:
        if full_plugin[field] is None or any(
            deleted[field] is None for deleted in delete_plugins
        ):
            plugin_se[field] = None
        else:
            plugin_se[field] = jackknife_se(
                [deleted[field] for deleted in delete_plugins]
            )

    display = display_plugin(mean, se_values)
    decision = checkpoint_decision(cell, checkpoint, mean, display)

    return {
        "checkpoint": checkpoint,
        "means": component_dict(mean),
        "se": component_dict(se_values),
        "covariance": covariance,
        "chain_means": chain_means,
        "plugin": full_plugin,
        "plugin_se": plugin_se,
        "display_3se": display,
        "decision": decision,
    }


def build_document(raw_bytes):
    cell, checkpoints, grouped, row_count = read_and_validate(raw_bytes)
    checkpoint_documents = [
        build_checkpoint(cell, checkpoint, grouped[checkpoint])
        for checkpoint in checkpoints
    ]

    return {
        "cell": cell,
        "raw_sha256": hashlib.sha256(raw_bytes).hexdigest(),
        "rows": row_count,
        "checkpoints": checkpoint_documents,
        "decision": checkpoint_documents[-1]["decision"],
    }


def controls_close(actual, expected, label):
    if not math.isclose(actual, expected, rel_tol=1e-12, abs_tol=1e-12):
        raise RuntimeError(
            f"control {label}: expected {expected}, obtained {actual}"
        )


def run_controls():
    control = point_plugin([0.75, 0.75, 0.5, 0.5, 1.0 / 6.0])
    controls_close(control["E_L"], 0.25, "E_L")
    controls_close(control["E_U"], 0.25, "E_U")
    controls_close(control["delta"], 0.0, "delta")
    controls_close(control["V_L"], 1.0 / 6.0, "V_L")
    controls_close(control["V_U"], 1.0 / 6.0, "V_U")
    controls_close(control["ratio_lower"], 2.0 / 3.0, "ratio_lower")
    controls_close(control["ratio_upper"], 2.0 / 3.0, "ratio_upper")

    negative = point_plugin([0.0, 1.0, 0.75, 0.25, 0.1])
    controls_close(negative["delta"], -0.5, "negative delta")
    if any(
        negative[field] is not None
        for field in ("V_L", "V_U", "ratio_lower", "ratio_upper")
    ):
        raise RuntimeError("negative-delta control produced V or ratios")

    inconsistent = point_plugin([0.9, 0.1, 0.0, 0.0, 0.1])
    if inconsistent["E_L"] is not None or inconsistent["E_U"] is not None:
        raise RuntimeError("inconsistent-E control did not null both E bounds")

    constant_se = jackknife_se([3.0 / 7.0] * 16)
    if constant_se != 0.0:
        raise RuntimeError("constant-delete control did not produce zero SE")


def main(argv=None):
    args = sys.argv[1:] if argv is None else argv

    if args == ["--controls"]:
        run_controls()
        return 0

    if len(args) != 2:
        raise SystemExit(
            "usage: python reader.py RAW_CSV OUTPUT_JSON\n"
            "       python reader.py --controls"
        )

    raw_path, output_path = args

    try:
        with open(raw_path, "rb") as source:
            raw_bytes = source.read()

        document = build_document(raw_bytes)
        serialized = json.dumps(document, indent=2, allow_nan=False) + "\n"

        # Serialization and all validation finish before exclusive creation.
        with open(output_path, "x", encoding="utf-8", newline="\n") as target:
            target.write(serialized)
    except (OSError, ValueError, csv.Error) as exc:
        raise SystemExit(f"reader.py: {exc}") from None

    return 0


if __name__ == "__main__":
    sys.exit(main())
