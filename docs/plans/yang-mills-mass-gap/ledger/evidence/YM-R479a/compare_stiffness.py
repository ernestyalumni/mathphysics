"""Check the R479a certified series, independent character sum, and quadrature."""

import argparse
from decimal import Decimal, localcontext
from pathlib import Path


BETAS = ("1/64", "1/16", "1/4", "1/2", "1", "2", "4", "8")
KEYS = [(str(d), beta, channel) for d, channels in ((2, "C"), (4, "ABC"))
        for beta in BETAS for channel in channels]
QUAD_KEYS = [(*key, order) for key in KEYS for order in ("96", "192")]
CHAR_KEYS = [("2", beta, "C") for beta in BETAS]
TOLERANCE = Decimal("5e-10")


def load(path, type_, keys, num_values, start=0, extras=0):
    lines = path.read_text().splitlines()
    if len(lines) != start + len(keys) + extras:
        raise ValueError(f"{path.name}: row count")
    output = {}
    for line, key in zip(lines[start:start + len(keys)], keys):
        parts = line.split()
        if (len(parts) != 1 + len(key) + num_values
                or parts[0] != type_ or tuple(parts[1:1 + len(key)]) != key):
            raise ValueError(f"{path.name}: expected {type_} {key}")
        values = tuple(Decimal(value) for value in parts[1 + len(key):])
        if not all(value.is_finite() for value in values):
            raise ValueError(f"{path.name}: nonfinite {key}")
        output[key] = values
    return output


def require_agreement(bounds, rows):
    worst = Decimal(0)
    for key, (value,) in rows.items():
        lower, upper = bounds[key[:3]]
        error = max(lower - value, value - upper, Decimal(0))
        if error > TOLERANCE:
            raise ValueError(f"missed certified interval {key}: {value} vs {lower}, {upper}")
        worst = max(worst, error)
    return worst


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bounds", type=Path)
    parser.add_argument("desktop", type=Path)
    parser.add_argument("laptop", type=Path)
    parser.add_argument("independent", type=Path)
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 72
        bounds = load(args.bounds, "BOUND", KEYS, 2)
        print("BOUND", len(bounds), "MAXIMUM_WIDTH",
              max(hi - lo for lo, hi in bounds.values()))
        for title, path, extras in (("DESKTOP", args.desktop, 0),
                                    ("LAPTOP", args.laptop, 0),
                                    ("MAC", args.independent, len(CHAR_KEYS))):
            values = load(path, "QUAD", QUAD_KEYS, 1, extras=extras)
            print(title, len(values), "MAXIMUM_DISTANCE", require_agreement(bounds, values))
        chars = load(args.independent, "CHAR", CHAR_KEYS, 1, start=len(QUAD_KEYS))
        print("CHAR", len(chars), "MAXIMUM_DISTANCE", require_agreement(bounds, chars))


if __name__ == "__main__":
    main()
