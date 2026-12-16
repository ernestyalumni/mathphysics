"""Compare the preregistered exact disk pressure fixtures."""

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

from disk_spectra import BETAS, DEGREES
from dyadic_scalar import expected_coefficients


def read(path):
    rows = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        row = json.loads(line)
        key = row["beta"], row["n"]
        if key in rows:
            raise ValueError("duplicate fixture")
        fields = {
            name: tuple(Q(int(endpoint, 16), 2**row["bits"]) for endpoint in values)
            for name, values in row["fields"].items()
        }
        if set(fields) != {"partition", "first", "second"}:
            raise ValueError("missing or additional field")
        if any(a > b for a, b in fields.values()):
            raise ValueError("reversed endpoints")
        for name in ("first", "second"):
            a, b = fields[name]
            if b-a >= Q(1, 2**160):
                raise ArithmeticError(f"directed enclosure too wide for {key} {name} in {path}")
        rows[key] = fields
    if tuple(rows) != tuple((beta, n) for beta in BETAS for n in DEGREES):
        raise ValueError("missing or reordered fixtures")
    return rows


def interval(first, second):
    a, b = first
    c, d = second
    lower, upper = max(a, c), min(b, d)
    if lower > upper:
        raise ArithmeticError("readers disagree")
    return lower, upper


def decimal(value, rounding):
    with localcontext() as ctx:
        ctx.prec = 12
        ctx.rounding = rounding
        return f"{Decimal(value.numerator) / Decimal(value.denominator):.11e}"


def display(value):
    return f"[{decimal(value[0], ROUND_FLOOR)},{decimal(value[1], ROUND_CEILING)}]"


def near(value, target, delta):
    return target-delta < value[0] <= value[1] < target+delta


def correct_sign(value, positive):
    return value[0] > 0 if positive else value[1] < 0


def compare(first, second):
    predictions = {}
    print("beta\tn\tpartition\tbeta_log_ratio\tbeta2_log_remainder\tb_exact\tc_exact")
    for (beta, n), a in first.items():
        b = second[beta, n]
        fields = {name: interval(a[name], b[name]) for name in a}
        if fields["partition"][0] <= 0:
            raise ArithmeticError("nonpositive partition enclosure")
        b_n, c_n = expected_coefficients(n)
        first_coefficient, second_coefficient = fields["first"], fields["second"]
        if beta >= 64:
            predictions[beta, n, "first_sign"] = correct_sign(first_coefficient, n == 8)
        if beta == 1024:
            predictions[beta, n, "first_limit"] = near(first_coefficient, b_n, Q(1, 1024))
            predictions[beta, n, "second_limit"] = near(second_coefficient, c_n, Q(1, 500))
        if beta >= 128 and n == 5:
            predictions[beta, n, "first_cancellation"] = near(first_coefficient, Q(0), Q(1, 1000))
        if beta in (512, 1024):
            predictions[beta, n, "second_sign"] = correct_sign(second_coefficient, c_n > 0)
        print("\t".join((
            str(beta), str(n), *(display(fields[name]) for name in ("partition", "first", "second")),
            str(b_n), str(c_n),
        )))
    print(f"overlapping_intervals\t{3*len(first)}")
    for (beta, n, name), outcome in predictions.items():
        print(f"{'PASS' if outcome else 'MISS'}\t{beta}\t{n}\t{name}")
    print(f"predictions\t{sum(predictions.values())}/{len(predictions)}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("usage: compare.py POISSON RATIOS")
    compare(read(sys.argv[1]), read(sys.argv[2]))
