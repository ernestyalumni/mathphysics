"""Compare directed exact-input reductions for the four registered fixtures."""

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction as Q
import json
from pathlib import Path
import sys


def load(path):
    out = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        row = json.loads(line)
        fields = {
            name: tuple(Q(int(endpoint, 16), 2**row["bits"]) for endpoint in pair)
            for name, pair in row["fields"].items()
        }
        out.append((row["case"], fields))
    return out


def decimal(value, rounding):
    with localcontext() as ctx:
        ctx.prec = 10
        ctx.rounding = rounding
        return f"{Decimal(value.numerator) / Decimal(value.denominator):.9e}"


def print_interval(interval):
    return f"[{decimal(interval[0], ROUND_FLOOR)},{decimal(interval[1], ROUND_CEILING)}]"


def compare(primary, reflected):
    if len(primary) != 4 or [key for key, _ in primary] != [key for key, _ in reflected]:
        raise ValueError("fixture lists differ")
    names = (
        "spin_error", "holder_bound", "spin_bound", "paired_loss",
        "long_loss_inner", "long_loss_cap", "magnetic_error", "magnetic_bound",
        "magnetic_trace_ratio", "magnetic_trace_floor", "zeta",
    )
    print("t\ts\tm\tJ\tv\tC\t" + "\t".join(names))
    predictions = {}
    improves = []
    for (case, first), (_, second) in zip(primary, reflected):
        if set(first) != set(names) or set(second) != set(names):
            raise ValueError("wrong report fields")
        common = {}
        for name in names:
            a, b = first[name], second[name]
            lower, upper = max(a[0], b[0]), min(a[1], b[1])
            if not 0 <= lower <= upper:
                raise ArithmeticError(f"disjoint or negative directed interval for {name} in {case}")
            common[name] = lower, upper
        spin = common["spin_error"][1]
        magnetic = common["magnetic_error"][1]
        tests = {
            "holder": spin <= common["holder_bound"][0],
            "spin": spin <= common["spin_bound"][0],
            "magnetic": magnetic <= common["magnetic_bound"][0],
            "trace": common["magnetic_trace_ratio"][0] >= common["magnetic_trace_floor"][1],
        }
        if case[4] == 8:
            improves.append(common["spin_bound"][1] < common["holder_bound"][0])
        predictions[tuple(case)] = tests
        print("\t".join([*map(str, case), *(print_interval(common[name]) for name in names)]))

    print(f"interval_matches\t{len(primary)*len(names)}")
    for case, checks in predictions.items():
        for name, result in checks.items():
            print(f"{'PASS' if result else 'MISS'}\t{name}\t{','.join(map(str, case))}")
    pass_count = sum(sum(checks.values()) for checks in predictions.values())
    better = sum(improves)
    outcome = "PASS" if better >= 2 else "MISS"
    print(f"{outcome}\tspin smaller than Holder at v=8\t{better}/{len(improves)}")
    print(f"predictions\t{pass_count + int(better >= 2)}/{4*len(primary)+1}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("usage: compare.py PRIMARY REFLECTED")
    compare(load(sys.argv[1]), load(sys.argv[2]))
