"""Reconcile the separately preregistered L128 R526a holdout."""

from decimal import Decimal as D
from pathlib import Path
import argparse

from compare_dyadic import NAMES, GROWTH, IDENTITY, reading


def read_extended(path, expected):
    records = {}
    count = 4 if expected == "HEAT20" else 1
    with path.open(encoding="ascii") as stream:
        for row in stream:
            tag, length, side, name, *fields = row.split()
            values = tuple(map(D, fields))
            if (tag != expected or length != "128" or side != "512" or name in records
                    or len(values) != count or any(not x.is_finite() or x <= 0 for x in values)):
                raise ValueError(f"malformed {expected} L128 row")
            records[name] = values
    if tuple(records) != NAMES:
        raise ValueError(f"missing or unordered {expected} L128 laws")
    return records


def compare(args):
    a = read_extended(args.desktop, "DIGIT")
    b = read_extended(args.laptop, "DIGIT")
    h = read_extended(args.heat, "HEAT20")
    numeric = []
    max_cuda = max_heat = max_rule = max_bound = D(0)
    for name in NAMES:
        norm = abs(h[name][1])
        gpu_delta = abs(a[name][0] - b[name][0])
        heat_delta = max(abs(gpu[name][0] - h[name][1]) for gpu in (a, b))
        rule_delta = abs(h[name][1] - h[name][0])
        ideal = max(h[name][2:])
        tolerance = D("2e-10") + D("3e-12") * norm
        max_cuda = max(max_cuda, gpu_delta)
        max_heat = max(max_heat, heat_delta)
        max_rule = max(max_rule, rule_delta)
        max_bound = max(max_bound, ideal)
        if (gpu_delta > D("3e-12") * (1 + norm) or max(heat_delta, rule_delta) > tolerance
                or ideal >= D("1e-11")):
            numeric.append(name)
    if any(abs(value - IDENTITY) > D("5e-12")
           for value in (a["uniform"][0], b["uniform"][0], *h["uniform"][:2])):
        numeric.append("uniform endpoint")
    print("STRETCH_NUMERIC", "FAIL" if numeric else "PASS", "CUDA_MAX", max_cuda,
          "GPU_HEAT_MAX", max_heat, "HEAT_RULE_MAX", max_rule, "IDEAL_MAX", max_bound)
    for error in numeric:
        print("NUMERIC_FAIL", error)
    if numeric:
        return True

    early = reading(args.core, "DIGIT", "core")
    held = reading(args.held, "DIGIT", "held")
    forecast = []
    ordered = [a[name][0] for name in NAMES]
    if any(x <= y for x, y in zip(ordered, ordered[1:])):
        forecast.append("law ordering")
    line_ratio = a["line"][0] / held[64, "line"][0]
    if a["line"][0] <= D(32) or not D(2) <= line_ratio <= D("2.10"):
        forecast.append("line")
    for name, u in zip(NAMES[:-1], GROWTH[:-1]):
        prior = held[64, name][0] - early[32, name][0]
        unseen = a[name][0] - held[64, name][0]
        if min(prior, unseen) <= 0:
            forecast.append(f"nonpositive increment for {name}")
            continue
        ratio = unseen / prior
        margin = D("0.008") if name == "critical" else D("0.02")
        print("STRETCH_INCREMENT", name, f"{ratio:.12g}", "REFERENCE", u)
        if (abs(ratio-u) > margin or (name in ("line", "bias") and ratio <= 1)
                or (name == "mild" and ratio >= 1)):
            forecast.append(f"increment ratio for {name}")
    for error in forecast:
        print("FORECAST_FAIL", error)
    print("STRETCH_FORECAST", "FAIL" if forecast else "PASS")
    return bool(forecast)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("desktop", "laptop", "heat", "core", "held"):
        parser.add_argument(name, type=Path)
    raise SystemExit(compare(parser.parse_args()))
