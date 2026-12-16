"""Check preregistered Maxwell numerical agreements and finite-size forecasts."""

from decimal import Decimal as D
from pathlib import Path
import argparse


STAGES = {"pilot": (4, 8), "core": (16, 32), "held": (64,)}
NAMES = ("line", "bias", "critical", "mild", "uniform")
GROWTH = (D(2), D(625) / D(512), D(1), D(25) / D(32), D("0.5"))
LINE = {
    4: D("3.25927983163652"),
    8: D("7.16565361954033"),
    16: D("15.1131914221047"),
    32: D("31.1476585350938"),
    64: D("63.3568022441910"),
}
IDENTITY = D(255) / D(512)


def reading(path, kind, stage):
    rows = {}
    order = []
    with path.open(encoding="ascii") as stream:
        for row in stream:
            if not row.strip():
                raise ValueError(f"blank {kind} record")
            tag, length, side, name, *numbers = row.split()
            key = (int(length), name)
            fields = tuple(map(D, numbers))
            count = 4 if kind == "HEAT" else 1
            if (tag != kind or int(side) != 4 * key[0] or key in rows
                    or len(fields) != count or any(not x.is_finite() or x <= 0 for x in fields)):
                raise ValueError(f"invalid {kind} record {key}")
            rows[key] = fields
            order.append(key)
    expected = [(length, name) for length in STAGES[stage] for name in NAMES]
    if order != expected:
        raise ValueError(f"wrong {kind} row order or domain")
    return rows


def numeric(stage, desktop_path, laptop_path, heat_path, direct_path):
    desktop = reading(desktop_path, "DIGIT", stage)
    laptop = reading(laptop_path, "DIGIT", stage)
    heat = reading(heat_path, "HEAT", stage)
    direct = reading(direct_path, "DIRECT", stage) if direct_path else None
    errors = []
    max_cuda = max_heat = max_quad = max_tail = max_direct = D(0)
    for key, row in desktop.items():
        length, name = key
        high = heat[key][1]
        tolerance = D("2e-10") + D("3e-12") * abs(high)
        device_difference = abs(row[0] - laptop[key][0])
        max_cuda = max(max_cuda, device_difference)
        if device_difference > D("3e-12") * (1 + abs(high)):
            errors.append(("CUDA_DIFFERENCE", key, device_difference))
        max_quad = max(max_quad, abs(high - heat[key][0]))
        if abs(high - heat[key][0]) > tolerance:
            errors.append(("HEAT_RULE_DIFFERENCE", key, abs(high - heat[key][0])))
        max_tail = max(max_tail, *heat[key][2:4])
        if max(heat[key][2:4]) >= D("1e-11"):
            errors.append(("HEAT_IDEAL_ERROR", key, max(heat[key][2:4])))
        reductions = [*row, *laptop[key], *heat[key][:2]]
        if direct:
            difference = abs(high - direct[key][0])
            max_direct = max(max_direct, difference)
            if difference > tolerance:
                errors.append(("DIRECT_DIFFERENCE", key, difference))
            reductions.extend(direct[key])
        for value in reductions[:2]:
            max_heat = max(max_heat, abs(high - value))
            if abs(high - value) > tolerance:
                errors.append(("DEVICE_HEAT_DIFFERENCE", key, abs(high - value)))
        if name == "line" and any(abs(value - LINE[length]) > D("2e-8") for value in reductions):
            errors.append(("LINE_ENDPOINT", key, reductions))
        if name == "uniform" and any(abs(value - IDENTITY) > D("5e-12") for value in reductions):
            errors.append(("UNIFORM_ENDPOINT", key, reductions))
    print("NUMERIC", stage, "ROWS", len(desktop),
          "CUDA_MAX", max_cuda, "GPU_HEAT_MAX", max_heat,
          "HEAT_RULE_MAX", max_quad, "IDEAL_HEAT_MAX", max_tail)
    if direct:
        print("DIRECT", stage, "ROWS", len(direct), "HEAT_MAX", max_direct)
    for error in errors:
        print("NUMERIC_FAIL", *error)
    print("R526A_NUMERIC", stage, "FAIL" if errors else "PASS")
    return bool(errors)


def growth(pilot_path, core_path, held_path):
    values = {}
    for stage, path in zip(STAGES, (pilot_path, core_path, held_path)):
        values.update({k: v[0] for k, v in reading(path, "DIGIT", stage).items()})
    errors = []
    for length in LINE:
        vector = [values[length, name] for name in NAMES]
        if any(a <= b for a, b in zip(vector, vector[1:])):
            errors.append(("VARIANCE_LAW_ORDER", length, vector))

    for name, u in zip(NAMES, GROWTH):
        normalized = []
        for k, length in zip(range(2, 7), LINE):
            collision_sum = sum(u ** j for j in range(k + 1))
            normalized.append(values[length, name] / collision_sum)
        print("COLLISION_RANGE", name, f"{min(normalized):.11g}", f"{max(normalized):.11g}")
        if max(normalized) > 2 * min(normalized):
            errors.append(("COLLISION_RANGE", name, normalized))

    windows = tuple((D(a), D(b)) for a, b in (
        ("2", "2.20"), ("1.05", "1.60"), ("1.03", "1.45"), ("0.99", "1.30"),
        ("0.99999999998", "1.00000000002"),
    ))
    for length in (16, 32):
        ratios = [values[2 * length, name] / values[length, name] for name in NAMES]
        print("DYADIC_RATIO", length, *(f"{ratio:.11g}" for ratio in ratios))
        if any(a <= b for a, b in zip(ratios, ratios[1:])):
            errors.append(("DYADIC_LAW_ORDER", length, ratios))
        for name, ratio, (lower, upper) in zip(NAMES, ratios, windows):
            if not lower <= ratio <= upper:
                errors.append(("DYADIC_RANGE", length, name, ratio))

    for name, u in zip(NAMES[:-1], GROWTH[:-1]):
        base = values[32, name] - values[16, name]
        latest = values[64, name] - values[32, name]
        if min(base, latest) <= 0:
            errors.append(("DYADIC_INCREMENT", name, base, latest))
            continue
        ratio = latest / base
        print("INCREMENT_RATIO", name, f"{ratio:.11g}", "REFERENCE", u)
        if (abs(ratio - u) > D("0.33") or
                (name in ("line", "bias") and ratio <= 1) or (name == "mild" and ratio >= 1)):
            errors.append(("INCREMENT_RATIO", name, ratio))
    for error in errors:
        print("FORECAST_FAIL", *error)
    print("R526A_FORECAST", "FAIL" if errors else "PASS")
    return bool(errors)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    stage = modes.add_parser("stage")
    stage.add_argument("stage", choices=STAGES)
    for name in ("desktop", "laptop", "heat"):
        stage.add_argument(name, type=Path)
    stage.add_argument("--direct", type=Path)
    final = modes.add_parser("growth")
    for name in STAGES:
        final.add_argument(name, type=Path)
    args = parser.parse_args()
    if args.mode == "stage":
        return numeric(args.stage, args.desktop, args.laptop, args.heat, args.direct)
    return growth(args.pilot, args.core, args.held)


if __name__ == "__main__":
    raise SystemExit(main())
