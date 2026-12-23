#!/usr/bin/env python3
"""Host-only exact directed binary64 export for the prospective CUDA reader."""

import argparse
import math
from fractions import Fraction
from pathlib import Path

from harmonic_overlap import parse_problem, read_json, require, write_json


def directed_float(value, upward):
    rounded = float(value)
    require(math.isfinite(rounded), "binary64 endpoint overflow")
    exact_rounded = Fraction.from_float(rounded)
    if upward and exact_rounded < value:
        rounded = math.nextafter(rounded, math.inf)
    if not upward and exact_rounded > value:
        rounded = math.nextafter(rounded, -math.inf)
    require(math.isfinite(rounded), "binary64 directed endpoint overflow")
    exact_rounded = Fraction.from_float(rounded)
    require(exact_rounded >= value if upward else exact_rounded <= value,
            "binary64 export did not enclose the exact endpoint")
    return rounded


def export_masses(problem):
    columns, _, _, _, _ = parse_problem(problem)
    lower = []
    upper = []
    for column in columns:
        for entry in column:
            lower.append(directed_float(entry.lo, upward=False).hex())
            upper.append(directed_float(entry.hi, upward=True).hex())
    return {"schema": "glue6q-binary64-mass-v1", "row_count": len(columns[0]),
            "column_count": len(columns), "layout": "column-major",
            "mass_lower_hex": lower, "mass_upper_hex": upper}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("problem", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    write_json(args.output, export_masses(read_json(args.problem)))


if __name__ == "__main__":
    main()
