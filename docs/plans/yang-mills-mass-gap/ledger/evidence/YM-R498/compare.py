"""Compare frozen YM-R498 reductions and print a compact receipt."""

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

DEGREES = (4, 8, 16, 32, 64, 128)
PRECISIONS = (128, 256, 512)
FIXTURES = ("massless", "gapped", "contaminated")


def read_rows(path):
    rows = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        dictionary = json.loads(line)
        row = {}
        for key, value in dictionary.items():
            if key in ("order", "bits"):
                if type(value) is not int:
                    raise ValueError(f"invalid integer for {key}")
                row[key] = value
            else:
                numerator, denominator = value.split("/")
                row[key] = Q(int(numerator, 16), int(denominator, 16))
        rows.append(row)
    if tuple(row["order"] for row in rows) != DEGREES:
        raise ValueError("missing, duplicate, or reordered degree")
    return rows


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def display(value, rounding=None):
    with localcontext() as ctx:
        ctx.prec = 12
        if rounding:
            ctx.rounding = rounding
        return f"{Decimal(value.numerator) / Decimal(value.denominator):.11e}"


def compare(first, second):
    common_keys = {
        "order", "bits", "massless", "gapped", "contaminated", "thermal",
        "norm", "gapped_ceiling",
        *(f"error_{bits}" for bits in PRECISIONS),
        *(f"{name}_{bits}" for name in FIXTURES for bits in PRECISIONS),
    }
    full_keys = common_keys | {"shell_low", "shell_high"}
    require(set(first) == set(second) == full_keys, "incorrect fields")
    order = first["order"]
    require(all(first[key] == second[key] for key in common_keys),
            f"unequal rational fields at degree {order}")
    left = max(first["shell_low"], second["shell_low"])
    right = min(first["shell_high"], second["shell_high"])
    require(left <= right, f"disjoint shell mass intervals at degree {order}")
    for row in (first, second):
        lower, upper = row["shell_low"], row["shell_high"]
        require(0 < lower <= upper < 1, f"invalid Gamma shell mass at {order}")
        require(upper - lower < Q(1, 2**256), f"crude shell enclosure at {order}")
        require(row["massless"] >= upper, f"central bound below actual shell mass at {order}")
    require(0 <= first["gapped"] <= first["gapped_ceiling"], f"bad support ceiling at {order}")
    require(first["contaminated"] == first["gapped"] + first["thermal"],
            f"failure of thermal additivity at {order}")
    require(first["thermal"] > 0, f"nonpositive atom contribution at {order}")
    norm, bits = first["norm"], first["bits"]
    require(norm / 2**bits <= Q(1, 1000), f"false precision at {order}")
    if bits:
        require(norm / 2**(bits-1) > Q(1, 1000), f"nonminimal precision at {order}")
    for exp in PRECISIONS:
        require(first[f"error_{exp}"] == norm / 2**exp, f"wrong error at {order}")
        for name in FIXTURES:
            require(first[f"{name}_{exp}"] == first[name] + norm / 2**exp,
                    f"wrong upper endpoint at {order}")
    fields = (
        order, display(left, ROUND_FLOOR), display(right, ROUND_CEILING),
        *(display(first[key]) for key in ("massless", "gapped", "gapped_ceiling", "thermal", "norm")),
        *(display(first[f"error_{exp}"]) for exp in PRECISIONS),
        bits,
    )
    print("\t".join(map(str, fields)))
    return len(common_keys) - 1  # Degree is an input index.


def predictions(rows):
    predictions = []
    for row in rows:
        order = row["order"]
        predictions.append((f"gapped below 1/100 at {order}", row["gapped"] < Q(1, 100)))
        if order == 128:
            predictions.append(("massless bound exceeds 1 at 128", row["massless"] > 1))
        if order in (64, 128):
            predictions.append((f"atom alone exceeds 1 at {order}", row["thermal"] > 1))
        if order in (32, 64, 128):
            exp = 4 * order
            predictions.append((f"radius {exp} bits exceeds 1 at {order}", row[f"error_{exp}"] > 1))
    for label, success in predictions:
        print(f"{'PASS' if success else 'MISS'}\t{label}")
    print(f"predictions\t{sum(success for _, success in predictions)}/{len(predictions)}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("usage: compare.py RECURRENCE BINOMIAL")

    recurrence_rows, binomial_rows = map(read_rows, sys.argv[1:])
    print("n\tshell_low\tshell_high\tmassless\tgapped\tgapped_ceiling\tthermal\tnorm\t"
          "error_128\terror_256\terror_512\tbits_for_error_1e-3")
    agrees = sum(compare(first, second) for first, second in zip(recurrence_rows, binomial_rows))
    print(f"exact_checks\t{agrees}\tshell_intervals\t{len(recurrence_rows)}")
    predictions(recurrence_rows)
