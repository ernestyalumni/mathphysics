"""Compare the two independent exact R528 arithmetic paths."""

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

from fixtures import DEGREES, DAMPING, FOLDED, MODES, SHELL_MEASURES, SHELL_WINDOWS


def read(path):
    rows = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        row = json.loads(line)
        key = tuple(row["key"])
        if key in rows:
            raise ValueError("duplicate fixture")
        fields = {}
        for name, value in row["fields"].items():
            if type(value) is int:
                fields[name] = Q(value)
            else:
                lo, hi = value.split("/")
                fields[name] = Q(int(lo, 16), int(hi, 16))
        rows[key] = fields
    return rows


def compare_folded(first, second):
    if first != second:
        raise ArithmeticError("direct and geometric finite folds differ")
    expected = tuple(
        (period, shift, window, str(a), str(gamma), name)
        for period, shift, window, a in MODES for gamma in DAMPING for name, _ in FOLDED
    )
    if tuple(first) != expected:
        raise ValueError("folded fixture keys differ")
    known = {
        "finite", "infinite", "tail", "backward",
        "tail_lower", "tail_upper", "backward_lower", "backward_upper",
    }
    for key, row in first.items():
        if set(row) != known:
            raise ValueError("wrong folded fields")
        if row["infinite"]-row["finite"] != row["tail"]+row["backward"]:
            raise ArithmeticError(f"folded decomposition at {key} failed")
        if not 0 <= row["finite"] <= row["infinite"]:
            raise ArithmeticError(f"folded positivity fails at {key}")
        for component in ("tail", "backward"):
            if not 0 <= row[component] <= row[f"{component}_lower"] <= row[f"{component}_upper"]:
                raise ArithmeticError(f"R525 {component} envelope fails at {key}")
    print(f"folded_rows\t{len(first)}\texact_fields\t{len(first)*len(known)}")


def decimal(value, rounding):
    with localcontext() as ctx:
        ctx.prec = 12
        ctx.rounding = rounding
        return f"{Decimal(value.numerator) / Decimal(value.denominator):.11e}"


def display(value):
    return f"[{decimal(value, ROUND_FLOOR)},{decimal(value, ROUND_CEILING)}]"


def compare_shell(first, second):
    if first != second:
        raise ArithmeticError("Taylor and residues do not match exactly")
    expected = tuple((n, name, window) for n in DEGREES
                     for name, _ in SHELL_MEASURES for window in SHELL_WINDOWS)
    if tuple(first) != expected:
        raise ValueError("shell fixture keys differ")
    fields = (
        "anchor_lower", "raw_shell", "ideal", "signed_window", "signed_error",
        "added_upper", "window_upper", "high_ceiling", "coefficient_norm",
    )
    print("n\tfixture\tM\t"+"\t".join(fields))
    predictions = {}
    for (n, name, window), row in first.items():
        if set(row) != set(fields):
            raise ValueError("wrong shell fields")
        if row["anchor_lower"] <= 0:
            raise ArithmeticError("bad anchor lower weight")
        if not row["window_upper"] >= row["ideal"] >= row["raw_shell"] >= 0:
            raise ArithmeticError(f"shell underbound at {n} {name} {window}")
        if row["signed_window"]+row["added_upper"] != row["window_upper"]:
            raise ArithmeticError("incorrect signed sum of interval endpoints")
        if row["signed_window"]+row["signed_error"] != row["ideal"]:
            raise ArithmeticError("incorrect signed error calculation")
        if window == 44:
            if name == "gapped" and n >= 4:
                predictions[n, "gapped below 1/100"] = row["ideal"] < Q(1, 100)
            if name == "gapped" and n >= 8:
                predictions[n, "window upper exceeds 1"] = row["window_upper"] > 1
            if name == "high":
                addition = row["ideal"]-first[n, "gapped", window]["ideal"]
                predictions[n, "high atom within support ceiling"] = 0 <= addition <= row["high_ceiling"]
        print(f"{n}\t{name}\t{window}\t" + "\t".join(display(row[field]) for field in fields))
    print(f"shell_rows\t{len(first)}\texact_fields\t{len(first)*len(fields)}")
    for (n, label), outcome in predictions.items():
        print(f"{'PASS' if outcome else 'MISS'}\t{n}\t{label}")
    print(f"predictions\t{sum(predictions.values())}/{len(predictions)}")


if __name__ == "__main__":
    if len(sys.argv) != 5:
        raise SystemExit("usage: compare.py DIRECT_FOLDED CLOSED_FOLDED DIRECT_SHELL CLOSED_SHELL")
    compare_folded(read(sys.argv[1]), read(sys.argv[2]))
    compare_shell(read(sys.argv[3]), read(sys.argv[4]))
