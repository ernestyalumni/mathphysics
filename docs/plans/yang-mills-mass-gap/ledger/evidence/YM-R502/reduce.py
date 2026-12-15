"""Check the registered R502 stdout reduction with exact decimal parsing."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
from pathlib import Path
import argparse


MODES = {8: (1, 2, 4), 256: (16, 20, 22), 2048: (32, 40, 41, 42, 43, 44, 45)}
DEGREES = {8: (), 256: (2,), 2048: (2, 4, 6)}
FIELD_COUNTS = {"GAP": 6, "TAIL": 2, "FOURIER": 4, "FILTER": 4, "MUTANT": 6, "AMP": 2}


def expected_keys():
    for links, beta, period, cutoff in product((2, 4), (1, 4, 8), MODES, (12, 24)):
        cell = (links, beta, period, cutoff)
        yield "GAP", cell, ()
        yield "TAIL", cell, ()
        for mode in MODES[period]:
            yield "FOURIER", cell, (mode,)
        for degree, shell in product(DEGREES[period], ("empty", "occupied")):
            yield "FILTER", cell, (shell, degree)
            yield "AMP", cell, (shell, degree)
        if period == 8:
            yield "MUTANT", cell, ()


def parse(path):
    result = {}
    with path.open(encoding="ascii") as stream:
        for line in stream:
            kind, links, beta, period, cutoff, *rest = line.split()
            cell = tuple(map(int, (links, beta, period, cutoff)))
            extra_count = {"FOURIER": 1, "FILTER": 2, "AMP": 2}.get(kind, 0)
            key_fields, numerical_fields = rest[:extra_count], rest[extra_count:]
            extra = {
                "FOURIER": lambda: (int(key_fields[0]),),
                "FILTER": lambda: (key_fields[0], int(key_fields[1])),
                "AMP": lambda: (key_fields[0], int(key_fields[1])),
            }.get(kind, tuple)()
            key = (kind, cell, extra)
            if key in result or len(numerical_fields) != FIELD_COUNTS[kind]:
                raise ValueError(f"invalid row layout {key}")
            bounds = tuple(map(Fraction, numerical_fields))
            if kind == "TAIL":
                if min(bounds) < 0:
                    raise ValueError(f"negative tail witness {key}")
                result[key] = bounds
            else:
                pairs = tuple(zip(bounds[::2], bounds[1::2]))
                if any(low > high for low, high in pairs):
                    raise ValueError(f"reversed interval in {key}")
                result[key] = pairs
    expected = set(expected_keys())
    if result.keys() != expected:
        raise ValueError(f"row keys differ, missing {expected - result.keys()}, "
                         f"extra {result.keys() - expected}")
    return result


def intersect(left, right):
    return max(left[0], right[0]) <= min(left[1], right[1])


def explain_number(value):
    with localcontext() as context:
        context.prec = 32
        return f"{Decimal(value.numerator) / Decimal(value.denominator):.10e}"


def analyze(rows):
    errors = []
    max_width = {"FOURIER": Fraction(0), "FILTER": Fraction(0)}
    width_limits = {"FOURIER": Fraction(1, 10**80), "FILTER": Fraction(1, 10**55)}
    for key, entries in rows.items():
        kind, (links, beta, period, cutoff), extra = key
        if cutoff == 12 and kind != "TAIL":
            other = rows[kind, (links, beta, period, 24), extra]
            if not all(intersect(a, b) for a, b in zip(entries, other)):
                errors.append(f"cutoff comparison {key}")
        if kind in width_limits:
            first, second = entries
            widest = max(high - low for low, high in entries)
            max_width[kind] = max(max_width[kind], widest)
            if not intersect(first, second) or widest > width_limits[kind]:
                errors.append(f"interval comparison or width {key}")
        if kind == "GAP":
            first_gap, next_gap, mass = entries
            if first_gap[0] <= 0 or next_gap[0] <= 9 * first_gap[1] / 8 or mass[0] <= 0:
                errors.append(f"shell support or mass {key}")
        if kind == "MUTANT":
            native, one_pad, wrong_period = entries
            if intersect(native, one_pad) or intersect(native, wrong_period):
                errors.append(f"mutant separation {key}")
        if kind == "FILTER":
            _, _, mass = rows["GAP", (links, beta, period, cutoff), ()]
            if extra[0] == "occupied" and entries[1][0] <= mass[1]:
                errors.append(f"occupied shell mass {key}")
            if period == 2048 and extra == ("empty", 6):
                relative_bound = max(interval[1] for interval in entries) / mass[0]
                if relative_bound > Fraction(1, 10):
                    errors.append(f"empty shell suppression {key}")
                if cutoff == 24:
                    print(f"EMPTY_RATIO {links} {beta} {explain_number(relative_bound)}")

    counts = Counter(key[0] for key in rows)
    for label in FIELD_COUNTS:
        print(f"ROWS {label} {counts[label]}")
    for label, width in max_width.items():
        print(f"MAX_WIDTH {label} {explain_number(width)}")
    tail = [value for key, value in rows.items() if key[0] == "TAIL"]
    print(f"MAX_TRACE_TAIL {explain_number(max(value[0] for value in tail))}")
    print(f"MAX_FOURIER_TAIL {explain_number(max(value[1] for value in tail))}")
    amp = max(value[0][1] for key, value in rows.items() if key[0] == "AMP")
    print(f"MAX_AMPLIFICATION {explain_number(amp)}")
    for error in errors:
        print(f"FAIL {error}")
    print(f"R502 REDUCTION {'FAILED' if errors else 'PASS'}")
    return bool(errors)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("primary_rows", type=Path)
    args = parser.parse_args()
    return analyze(parse(args.primary_rows))


if __name__ == "__main__":
    raise SystemExit(main())
