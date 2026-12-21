#!/usr/bin/env python3
"""Independent NA1r fork reducer, based on the frozen registration only."""

import argparse
from fractions import Fraction
from itertools import product
import json
import math
from pathlib import Path
import re
import sys

LABELS = ("equilibrium_1", "equilibrium_2", "exterior_1", "exterior_2")
COMPONENTS = ("center", "broad", "half_wave_0", "half_wave_1",
              "half_wave_2", "half_wave_3")
COLUMNS = (
    "# columns: O config observed plaquette shift0 shift1 shift2 shift3 X... "
    "| Z config cube_id z0 z1 z2 z3 q weight label replica X..."
)
MEASUREMENT = re.compile(r"[+-]?[0-9]+\.[0-9]{17}[eE][+-]?[0-9]+\Z")
NUMBER = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)"
                    r"(?:[eE][+-]?[0-9]+)?\Z")
UNSIGNED = re.compile(r"(?:0|[1-9][0-9]*)\Z")
SIGNED = re.compile(r"(?:0|-?[1-9][0-9]*)\Z")
UINT32_MAX = 2**32 - 1
UINT64_MAX = 2**64 - 1
MEANS = ("observed_mean", "lower", "upper", "gap", "old",
         "equilibrium_1_mean_change", "equilibrium_2_mean_change")
RATIOS = ("lower", "upper", "gap", "old")


class SchemaError(ValueError):
    """An invalid or incomplete registered raw file."""


def unsigned(token, label):
    if not UNSIGNED.fullmatch(token):
        raise SchemaError(f"invalid unsigned integer for {label}: {token!r}")
    return int(token)


def signed(token, label):
    if not SIGNED.fullmatch(token):
        raise SchemaError(f"invalid signed integer for {label}: {token!r}")
    return int(token)


def finite_number(token, label, scientific=False):
    pattern = MEASUREMENT if scientific else NUMBER
    if not pattern.fullmatch(token):
        raise SchemaError(f"invalid numeric format for {label}: {token!r}")
    value = float(token)
    if not math.isfinite(value):
        raise SchemaError(f"nonfinite {label}")
    return value


def require(condition, message):
    if not condition:
        raise SchemaError(message)


def finite_derived(value, label):
    if not math.isfinite(value):
        raise ValueError(f"nonfinite calculated {label}")
    return value


class RawReader:
    def __init__(self, stream):
        self.stream = stream
        self.line = 0

    def next_line(self):
        line = self.stream.readline()
        self.line += 1
        require(line.endswith("\n"), f"line {self.line}: missing complete line")
        require("\r" not in line, f"line {self.line}: invalid line ending")
        return line[:-1]

    def exact_line(self, expected):
        require(self.next_line() == expected,
                f"line {self.line}: expected {expected!r}")

    def header_values(self, keys):
        tokens = self.next_line().split(" ")
        require(len(tokens) == 1 + 2 * len(keys) and tokens[0] == "#",
                f"line {self.line}: malformed header")
        require(tuple(tokens[1::2]) == keys,
                f"line {self.line}: wrong header keys/order")
        return dict(zip(keys, tokens[2::2]))

    def read_header(self):
        self.exact_line("# YM-NA1r forks v1")
        raw = {}
        for keys in (
            ("group", "beta", "n", "window", "side"),
            ("configs", "cubes", "therm", "separation", "outer_or"),
            ("inner", "inner_or", "eps", "steps", "tests"),
            ("seed", "inner_seed", "real_bytes", "gpu"),
            ("device",),
        ):
            raw.update(self.header_values(keys))
        self.exact_line(COLUMNS)

        header = {"group": raw["group"]}
        require(header["group"] in ("su2", "u1"), "unsupported gauge group")
        for key in ("beta", "eps"):
            header[key] = finite_number(raw[key], key)
        for key in ("n", "window", "side", "configs", "cubes", "therm",
                    "separation", "outer_or", "inner", "inner_or", "tests",
                    "seed", "inner_seed", "real_bytes", "gpu", "device"):
            header[key] = unsigned(raw[key], key)
        header["steps"] = [
            unsigned(token, "flow step") for token in raw["steps"].split(",")
        ]
        require(all(a <= b for a, b in zip(header["steps"], header["steps"][1:])),
                "nonmonotone flow steps")
        require(header["tests"] == len(COMPONENTS), "expected six tests per level")
        require(all(header[key] > 0 and header[key] % 2 == 0
                    for key in ("n", "window", "side")),
                "geometry must be positive and even")
        require(header["side"] >= header["window"] + 2 * header["n"],
                "insufficient torus padding")
        require(header["configs"] >= 2 and header["cubes"] > 0,
                "need at least two configurations and one cube")
        require(header["real_bytes"] in (4, 8) and header["gpu"] in (0, 1),
                "invalid precision/device type")
        require(header["seed"] < UINT64_MAX and
                header["inner_seed"] == header["seed"] + 1,
                "inner seed must be nonoverflowing seed+1")
        require(4 * header["configs"] * header["cubes"] <= UINT32_MAX,
                "replica identifier overflow")
        require(all(header[key] <= UINT32_MAX for key in
                    ("therm", "separation", "outer_or", "inner", "inner_or")),
                "individual sweep count overflow")
        require(all(step <= UINT32_MAX for step in header["steps"]),
                "flow step overflow")
        require(header["inner"] * (1 + header["inner_or"]) <= UINT32_MAX + 1,
                "inner sweep index overflow")
        return header

    def row(self, width, tag):
        tokens = self.next_line().split()
        require(len(tokens) == width and tokens[0] == tag,
                f"line {self.line}: expected {tag} row with {width} fields")
        return tokens

    def read_all(self):
        header = self.read_header()
        n = header["n"]
        window = header["window"]
        side = header["side"]
        cubes = header["cubes"]
        columns = len(COMPONENTS) * len(header["steps"])
        proposal = Proposal(n, window)
        samples = [[] for _ in range(columns)]

        for config in range(header["configs"]):
            tokens = self.row(8 + columns, "O")
            require(unsigned(tokens[1], "configuration") == config and
                    tokens[2] == "observed",
                    f"line {self.line}: wrong observed configuration or label")
            finite_number(tokens[3], "plaquette", scientific=True)
            origin = [unsigned(value, "torus origin") for value in tokens[4:8]]
            require(all(0 <= coord < side for coord in origin),
                    f"line {self.line}: torus origin out of range")
            observed_tokens = tuple(tokens[8:])
            observed = [finite_number(value, "observed measurement", scientific=True)
                        for value in observed_tokens]
            # Preserve every signed contribution within each outer configuration.
            draws = [[] for _ in range(columns)]

            for cube in range(cubes):
                features = []
                feature_tokens = []
                first_geometry = None
                first_q_weight = None
                weight = None
                for label_index, label in enumerate(LABELS):
                    tokens = self.row(11 + columns, "Z")
                    require(unsigned(tokens[1], "configuration") == config and
                            unsigned(tokens[2], "cube identifier") == cube,
                            f"line {self.line}: wrong configuration/cube order")
                    corner = tuple(signed(value, "relative cube corner")
                                   for value in tokens[3:7])
                    require(all(1 - n <= coord <= window - 1 for coord in corner),
                            f"line {self.line}: cube corner out of range")
                    q = finite_number(tokens[7], "proposal probability",
                                      scientific=True)
                    this_weight = finite_number(tokens[8], "importance weight",
                                                scientific=True)
                    require(0.0 < q <= 1.0 and this_weight > 0.0,
                            f"line {self.line}: invalid q or weight")
                    replica = 1 + (4 * config + label_index) * cubes + cube
                    require(tokens[9] == label and
                            unsigned(tokens[10], "replica") == replica,
                            f"line {self.line}: wrong fork label/replica")

                    if label_index == 0:
                        first_geometry = corner
                        first_q_weight = (tokens[7], tokens[8])
                        weight = this_weight
                        q_expected = proposal.probability(corner)
                        # Registry fixes the probability law; the tolerance
                        # allows independently ordered binary64 exponentials
                        # and sums, not an altered proposal.
                        require(math.isclose(q, q_expected, rel_tol=2e-12),
                                f"line {self.line}: q disagrees with registered mixture")
                        require(math.isclose(this_weight, 1.0 / (n**4 * q),
                                             rel_tol=5e-13),
                                f"line {self.line}: wrong importance weight")
                    else:
                        require(corner == first_geometry and
                                (tokens[7], tokens[8]) == first_q_weight,
                                f"line {self.line}: fork geometry/q/weight changed")

                    feature_tokens.append(tuple(tokens[11:]))
                    features.append([
                        finite_number(value, "fork measurement", scientific=True)
                        for value in tokens[11:]
                    ])

                if header["inner"] == 0:
                    # Registered t=0 identity control. Round-trip tokens must
                    # agree exactly, including all flow levels.
                    require(feature_tokens[0] == observed_tokens and
                            feature_tokens[1] == observed_tokens and
                            feature_tokens[2] == feature_tokens[3],
                            f"configuration {config} cube {cube}: t=0 identity failed")

                for j, (o, f1, f2, g1, g2) in enumerate(zip(observed, *features)):
                    values = fork_quantities(o, f1, f2, g1, g2, weight)
                    for value in values:
                        finite_derived(value, "cube contribution")
                    draws[j].append(values)

            for j, (o, cube_values) in enumerate(zip(observed, draws)):
                per_config = tuple(math.fsum(values) / cubes
                                   for values in zip(*cube_values))
                samples[j].append((o, *per_config))

        self.exact_line("# END")
        require(self.stream.read(1) == "", "unexpected data after # END")
        return header, samples


class Proposal:
    def __init__(self, n, window):
        # NA1 registration: uniform mixture over 1-n,...,W-1 and
        # Gaussian width W/5 around the centered side-n cube.
        self.minimum = 1 - n
        self.count = window + n - 1
        center = (window - n) / 2.0
        width = window / 5.0
        unnormalized = [
            math.exp(-0.5 * ((z - center) / width)**2)
            for z in range(self.minimum, window)
        ]
        total = math.fsum(unnormalized)
        self.gaussian = [value / total for value in unnormalized]

    def probability(self, corner):
        product_probability = math.prod(self.gaussian[z - self.minimum]
                                        for z in corner)
        return 0.05 / self.count**4 + 0.95 * product_probability


def fork_quantities(o, f1, f2, g1, g2, w):
    """Works with exact rationals or floats. Keep signed products."""
    lower = w * (f1 - f2)**2 / 2
    upper = w * (o - g1) * (o - g2)
    gap = upper - lower
    old = w * ((o - f1)**2 + (o - f2)**2) / 4
    return lower, upper, gap, old, w * (f1 - o), w * (f2 - o)


def statistic(samples):
    count = len(samples)
    require(count > 0, "empty statistic")
    result = dict(zip(MEANS, (math.fsum(values) / count
                             for values in zip(*samples))))
    variance = None
    if count >= 2:
        variance = math.fsum((sample[0] - result["observed_mean"])**2
                             for sample in samples) / (count - 1)
        finite_derived(variance, "sample variance")
    result["variance"] = variance
    for key in RATIOS:
        result[key + "_ratio"] = (
            result[key] / variance if variance is not None and variance > 0
            else None
        )
    for key, value in result.items():
        if value is not None:
            finite_derived(value, key)
    return result


def jackknife(samples):
    count = len(samples)
    block_count = min(25, count)
    block_ids = [block_count * i // count for i in range(count)]
    estimate = statistic(samples)
    replicates = [
        statistic([row for row, owner in zip(samples, block_ids) if owner != block])
        for block in range(block_count)
    ]
    result = {}
    for key, value in estimate.items():
        values = [replicate[key] for replicate in replicates]
        if value is None or any(item is None for item in values):
            # A delete-block sample with undefined variance/ratio cannot
            # silently be dropped, assigned zero, or used for a confidence rule.
            error = None
        else:
            mean = math.fsum(values) / block_count
            error = math.sqrt((block_count - 1) / block_count *
                              math.fsum((item - mean)**2 for item in values))
            finite_derived(error, "jackknife " + key)
        result[key] = {"estimate": value, "se": error}
    return result


def close_to_target(metric, target, errors):
    estimate, se = metric["estimate"], metric["se"]
    if estimate is None or se is None:
        return None
    return abs(estimate - target) <= errors * se


def haar_decision(header, rows):
    # The registered Haar calibration uses the unflowed marks at beta=0
    # with equilibrium-start and exterior-start forks each thermally refreshed.
    eligible = (header["group"] == "su2" and header["beta"] == 0
                and header["inner"] >= 1 and header["therm"] >= 1
                and header["separation"] >= 1 and header["inner_or"] == 0
                and header["outer_or"] == 0 and header["steps"][0] == 0)
    if not eligible:
        return {"status": "NOT_APPLICABLE"}
    target = 1 + 2 / header["n"]
    checks = {}
    for row in rows:
        if row["level"] == 0 and row["component"] in ("center", "broad"):
            metrics = row["statistics"]
            checks[row["component"]] = {
                "lower_ratio": close_to_target(metrics["lower_ratio"], target, 3.5),
                "upper_ratio": close_to_target(metrics["upper_ratio"], target, 3.5),
                "paired_gap": close_to_target(metrics["gap"], 0.0, 3.5),
            }
    require(len(checks) == 2, "missing registered Haar components")
    decisions = [value for group in checks.values() for value in group.values()]
    status = ("UNRESOLVED" if any(value is None for value in decisions)
              else "PASS" if all(decisions) else "FAIL")
    return {"status": status, "exact_ratio": target, "sigma_multiple": 3.5,
            "checks": checks}


def narrowness(metrics):
    lower, lower_se = metrics["lower"]["estimate"], metrics["lower"]["se"]
    gap, gap_se = metrics["gap"]["estimate"], metrics["gap"]["se"]
    if lower_se is None or gap_se is None:
        return {"status": "UNRESOLVED", "lower_minus_3se": None,
                "gap_plus_3se": None}
    lower_bound = lower - 3 * lower_se
    gap_upper = gap + 3 * gap_se
    if gap < -3 * gap_se:
        status = "REVIEW"
    elif lower > 0 and lower_bound > 0 and gap_upper <= 0.10 * lower_bound:
        status = "NARROW"
    else:
        status = "UNRESOLVED"
    return {"status": status, "lower_minus_3se": lower_bound,
            "gap_plus_3se": gap_upper}


def reduce_file(path):
    with path.open("r", encoding="ascii", newline="") as stream:
        header, samples = RawReader(stream).read_all()
    rows = []
    for index, column in enumerate(samples):
        level, component = divmod(index, len(COMPONENTS))
        metrics = jackknife(column)
        rows.append({"level": level, "flow_steps": header["steps"][level],
                     "component": COMPONENTS[component],
                     "statistics": metrics,
                     "wilson_empirical_narrowness": (
                         narrowness(metrics) if header["beta"] > 0
                         else {"status": "NOT_APPLICABLE"}
                     )})
    return {
        "schema": "YM-NA1rp independent reducer v1",
        "header": header,
        "jackknife_blocks": min(25, header["configs"]),
        "jackknife_block_mode": ("25_contiguous" if header["configs"] >= 25
                                 else "N_singletons"),
        "mean_change_sign": "weight*(fork-observed)",
        "variance_divisor": "N-1 (recomputed after deleting a block)",
        "ratio_error_if_variance_missing_or_zero": None,
        "t0_identity": "PASS" if header["inner"] == 0 else "NOT_APPLICABLE",
        "haar_calibration": haar_decision(header, rows),
        "components": rows,
    }


# ----------------------------------------------------------------------
# Independently enumerate the registered exact analytical controls.

def multiply(a, b):
    size = len(a)
    return [[sum(a[i][k] * b[k][j] for k in range(size))
             for j in range(size)] for i in range(size)]


def power(matrix, n):
    size = len(matrix)
    result = [[Fraction(i == j) for j in range(size)] for i in range(size)]
    base = matrix
    while n:
        if n % 2:
            result = multiply(result, base)
        n //= 2
        if n:
            base = multiply(base, base)
    return result


def enumerate_joint(transition, values, time, exterior):
    """All O,F1,F2,G1,G2 states, with the equilibrium law uniform."""
    size = len(transition)
    states = range(size)
    kernel = power(transition, time)
    uniform = Fraction(1, size)
    means = [Fraction(0) for _ in range(4)]
    probability = Fraction(0)
    for o, f1, f2, g1, g2 in product(states, repeat=5):
        p = (uniform * kernel[o][f1] * kernel[o][f2]
             * kernel[exterior][g1] * kernel[exterior][g2])
        probability += p
        contributions = fork_quantities(values[o], values[f1], values[f2],
                                         values[g1], values[g2], Fraction(1))
        for index in range(4):
            means[index] += p * contributions[index]
    if probability != 1:
        raise ValueError("joint probability does not sum to one")
    mean = sum(values) * uniform
    variance = sum((value - mean)**2 for value in values) * uniform
    return [variance, *means]


def exact_controls():
    lam = Fraction(999, 1000)
    bits = tuple(product((0, 1), repeat=2))
    slow = [[Fraction(1, 2) * ((lam if c1 == c2 else 0) + (1 - lam) / 2)
             for _, c2 in bits] for _, c1 in bits]
    values = [Fraction(a + c, 2) for a, c in bits]
    v, lower, upper, gap, old = enumerate_joint(slow, values, 20, 0)
    expected = [Fraction(1, 8), (2 - lam**40) / 16,
                (2 + lam**40) / 16, lam**40 / 8, (2 - lam**20) / 16]
    if [v, lower, upper, gap, old] != expected:
        raise ValueError("slow two-bit control failed")
    half_old = enumerate_joint(slow, values, 10, 0)[-1]
    growth = (old - half_old) / half_old
    if not (lower < v < upper and growth <= Fraction(1, 100)):
        raise ValueError("slow two-bit comparison failed")

    reset = Fraction(1, 4)
    cycle = [[(1 - reset if j == (i + 1) % 3 else 0) + reset / 3
              for j in range(3)] for i in range(3)]
    cycle_values = enumerate_joint(cycle, [Fraction(1), Fraction(0), Fraction(0)],
                                   1, 0)
    cycle_expected = [Fraction(2, 9), Fraction(7, 72), Fraction(41, 144),
                      Fraction(41, 144) - Fraction(7, 72), Fraction(11, 36)]
    if cycle_values != cycle_expected:
        raise ValueError("cycle/reset control failed")

    # E[(b+eta)^2] and E[(b+eta)^4] by exact normal moments.
    b = Fraction(2)
    second = b**2 + 1
    fourth = b**4 + 6 * b**2 + 3
    gaussian_variance = fourth - second**2
    gaussian = [second, gaussian_variance, fourth - 8 * second + 16,
                gaussian_variance, fourth - 2 * second * second + second**2]
    if gaussian != [5, 18, 19, 18, 18]:
        raise ValueError("Gaussian quadratic control failed")

    first = fork_quantities(*map(Fraction, (2, 1, 3, 1, 4, 2)))
    second_draw = fork_quantities(*map(Fraction, (2, 1, 2, 0, 1, 1)))
    averages = [(a + b) / 2 for a, b in zip(first[:4], second_draw[:4])]
    if (first[:4] != (4, -4, -8, 1) or
            second_draw[:4] != (Fraction(1, 2), 2, Fraction(3, 2), Fraction(1, 4))
            or averages != [Fraction(9, 4), -1, Fraction(-13, 4), Fraction(5, 8)]):
        raise ValueError("signed reduction control failed")
    return {
        "status": "PASS",
        "slow_two_bit": list(map(str, expected)),
        "slow_old_relative_growth": str(growth),
        "cycle_reset": list(map(str, cycle_values)),
        "gaussian_quadratic": list(map(str, gaussian)),
        "signed_fixture_averages": list(map(str, averages)),
        "model_value_order": ["variance", "lower", "upper", "gap", "old"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw_file", nargs="?", type=Path)
    parser.add_argument("--arithmetic-controls", action="store_true")
    args = parser.parse_args()
    if (args.raw_file is None) == (not args.arithmetic_controls):
        parser.error("supply either RAW_FILE or --arithmetic-controls")
    try:
        result = (exact_controls() if args.arithmetic_controls
                  else reduce_file(args.raw_file))
        print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    except (ValueError, UnicodeError, OverflowError, OSError) as error:
        print(f"NA1rp reduction failed: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
