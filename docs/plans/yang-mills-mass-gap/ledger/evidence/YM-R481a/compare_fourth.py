"""Compare frozen R481a fourth-response readers against the directed enclosure."""

import argparse
from decimal import Decimal, localcontext
from pathlib import Path


BETAS = ("1/64", "1/16", "1/4", "1/2", "1", "2", "4", "8")
FOURTH_KEYS = tuple((str(d), beta) for d in (2, 4) for beta in BETAS)
QUADRATURE_KEYS = tuple((*key, str(order)) for key in FOURTH_KEYS
                        for order in (96, 192))
CHARACTER_KEYS = tuple(("2", beta) for beta in BETAS)
TOLERANCE = Decimal("2e-8")


def require(test, label):
    if not test:
        raise ValueError(label)


def read_file(path, schemas):
    rows = {}
    for row in path.read_text().splitlines():
        tag, *items = row.split()
        require(tag in schemas, f"{path.name}: unexpected tag {tag}")
        keys, value_count = schemas[tag]
        require(len(items) == len(keys[0]) + value_count,
                f"{path.name}: wrong columns in {row}")
        key = tuple(items[:-value_count])
        values = tuple(map(Decimal, items[-value_count:]))
        records = rows.setdefault(tag, {})
        require(key not in records and all(value.is_finite() for value in values),
                f"{path.name}: duplicate key or invalid value in {row}")
        records[key] = values
    for tag, (keys, _) in schemas.items():
        require(set(rows.get(tag, {})) == set(keys), f"{path.name}: bad {tag} grid")
    return rows


def interval_distance(value, lower, upper):
    return max(lower - value, value - upper, Decimal(0))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for side in ("directed", "desktop", "laptop", "arm"):
        parser.add_argument(side, type=Path)
    args = parser.parse_args()
    fourth = read_file(args.directed, {"FOURTH": (FOURTH_KEYS, 2)})["FOURTH"]
    q4 = {"Q4": (QUADRATURE_KEYS, 1)}
    reference = read_file(args.arm, {**q4, "C4": (CHARACTER_KEYS, 1)})
    desktop = read_file(args.desktop, q4)["Q4"]
    laptop = read_file(args.laptop, q4)["Q4"]
    with localcontext() as ctx:
        ctx.prec = 100
        differences = []
        widths = []
        for key in FOURTH_KEYS:
            lo, hi = fourth[key]
            require(lo <= hi and hi - lo < Decimal("1e-18"), f"interval width {key}")
            widths.append(hi - lo)
            same_fixture = []
            for reader in (desktop, laptop, reference["Q4"]):
                for order in ("96", "192"):
                    (value,) = reader[(*key, order)]
                    differences.append(interval_distance(value, lo, hi))
                    same_fixture.append(value)
            if key in reference["C4"]:
                (value,) = reference["C4"][key]
                differences.append(interval_distance(value, lo, hi))
                same_fixture.append(value)
            require(max(same_fixture) - min(same_fixture) <= TOLERANCE,
                    f"reader or order disagreement {key}")
            print("FOURTH", *key, lo, hi, "negative" if hi < 0 else "sign_prediction_failed")
        require(max(differences) <= TOLERANCE, "outside registered agreement tolerance")
        print("audited_intervals", len(widths), "reader_comparisons", len(differences),
              "maximum_width", max(widths), "maximum_distance", max(differences))


if __name__ == "__main__":
    main()
