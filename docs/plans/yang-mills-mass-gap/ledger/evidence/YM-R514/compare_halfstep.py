"""Compare the independently enclosed physical and electric half-step words."""

import sys

from compare import load, print_interval

FIELDS = (
    "electric_pair", "physical_pair", "electric_heat", "physical_heat",
    "spin_error", "holder_bound", "spin_bound", "magnetic_error", "magnetic_bound",
    "magnetic_trace_ratio", "magnetic_trace_floor",
)


def overlap(*intervals):
    lower = max(a for a, _ in intervals)
    upper = min(b for _, b in intervals)
    if not 0 <= lower <= upper:
        raise ArithmeticError("negative or disjoint interval")
    return lower, upper


def compare(first, second):
    if len(first) != 3 or [key for key, _ in first] != [key for key, _ in second]:
        raise ValueError("fixture lists differ")
    print("t\ts\tm\tJ\tC\t" + "\t".join(FIELDS))
    reports = {}
    better = []
    for (case, a), (_, b) in zip(first, second):
        if set(a) != set(FIELDS) or set(b) != set(FIELDS):
            raise ValueError("incorrect half-step report fields")
        merged = {name: overlap(a[name], b[name]) for name in FIELDS}
        overlap(merged["electric_pair"], merged["physical_pair"])
        overlap(merged["electric_heat"], merged["physical_heat"])
        if min(merged["electric_heat"][0], merged["electric_pair"][0]) <= 0:
            raise ArithmeticError("nonpositive marked value or normalization")
        checks = {
            "holder": merged["spin_error"][1] <= merged["holder_bound"][0],
            "spin": merged["spin_error"][1] <= merged["spin_bound"][0],
            "magnetic": merged["magnetic_error"][1] <= merged["magnetic_bound"][0],
            "trace": merged["magnetic_trace_ratio"][0] >= merged["magnetic_trace_floor"][1],
        }
        better.append(merged["spin_bound"][1] < merged["holder_bound"][0])
        print("\t".join([*map(str, case), *(print_interval(merged[name]) for name in FIELDS)]))
        reports[tuple(case)] = checks
    print(f"interval_matches\t{len(first)*len(FIELDS)}\tphysical_identities\t{2*len(first)}")
    for case, checks in reports.items():
        for name, outcome in checks.items():
            print(f"{'PASS' if outcome else 'MISS'}\t{name}\t{','.join(map(str, case))}")
    print(f"{'PASS' if any(better) else 'MISS'}\tspin improves on Holder\t{sum(better)}/{len(better)}")
    count = sum(sum(checks.values()) for checks in reports.values()) + int(any(better))
    print(f"predictions\t{count}/{4*len(first)+1}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("usage: compare_halfstep.py PRIMARY REFLECTED")
    compare(load(sys.argv[1]), load(sys.argv[2]))
