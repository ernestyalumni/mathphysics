#!/usr/bin/env python3
"""Compare the frozen R437 readers with each other and with published Stage I rows."""

import argparse
from fractions import Fraction
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_baseline(path):
    sectors = {}
    for row in path.read_text().splitlines():
        parts = row.split()
        if parts[:2] != ["sector", "cube"]:
            continue
        _, _, coupling, sector, mode, dim, _, z2, p0, reject, marked = parts
        require(mode == "integer" and dim == "16384", "wrong baseline format")
        retained_once = int(z2) - int(reject)
        require(0 <= int(p0) <= retained_once <= int(z2), "wrong baseline retention")
        if coupling == "free":
            require(int(p0) == retained_once, "free repeated and one-time retention differ")
        sectors[coupling, int(sector)] = tuple(map(int, (z2, p0, marked)))
    require(len(sectors) == 16, "missing Stage I baseline records")
    return sectors


def compare(primary, independent, baseline):
    data = primary.read_bytes()
    reference = independent.read_bytes()
    if data != reference:
        for i, (left, right) in enumerate(zip(data.splitlines(), reference.splitlines()), 1):
            require(left == right, f"reader mismatch on record {i}")
        raise ValueError("reader sizes or newline styles differ")
    rows = iter(data.decode("ascii").splitlines())
    summaries = []
    for coupling in ("free", "interacting"):
        a_sum = c_sum = 0
        keep_even = Fraction(0)
        keep_fit = Fraction(0)
        for p in range(0, 16, 2):
            tag, regime, *values = next(rows).split()
            i, j, a, d, c, h = map(int, values)
            require((tag, regime, i, j) == ("block", coupling, p, p ^ 15),
                    "block header differs from schema")
            require(a > 0 and d > 0 and 0 <= c and c * c <= a * d, "block is not PSD")
            delta = a - d
            sign = 1 if delta >= 0 else -1
            require(h == sign * (16 * abs(delta) // (a + d)), "bad registered tilt")
            a_sum += a + d
            c_sum += 2 * c
            keep_even += Fraction(a + d + 2 * c, 2)
            u, v = 16 + h, 16 - h
            keep_fit += Fraction(u * u * a + v * v * d + 2 * u * v * c, u * u + v * v)
        z_total = c_total = 0
        repeated_even = repeated_fit = retained_empty = Fraction(0)
        for sector in range(8):
            tag, regime, s, z2, p0, even, fit = next(rows).split()
            require((tag, regime, int(s)) == ("trace", coupling, sector),
                    "sector trace header differs from schema")
            old_z2, old_p0, old_marked = baseline[coupling, sector]
            require((int(z2), int(p0)) == (old_z2, old_p0), "old trace changed")
            z_total += old_z2
            c_total += old_marked
            even, fit = Fraction(even), Fraction(fit)
            require(0 < even <= old_z2 and 0 < fit <= old_z2, "invalid repeated trace")
            if coupling == "free":
                require(fit > even, "free sector prediction failed")
            repeated_even += even
            repeated_fit += fit
            retained_empty += old_p0
        require((a_sum, c_sum) == (z_total, c_total), "full density mismatches baseline")
        tag, regime, even, fit = next(rows).split()
        require((tag, regime) == ("retention", coupling), "wrong retention header")
        require((Fraction(even), Fraction(fit)) == (keep_even / z_total, keep_fit / z_total),
                "single rejection values mismatch")
        require((keep_fit - keep_even) / z_total >= Fraction(1, 6912),
                "registered thermal gain missed")
        require(keep_even * keep_even <= z_total * repeated_even
                and keep_fit * keep_fit <= z_total * repeated_fit, "repetition bound missed")
        summaries.append((coupling, z_total, keep_even / z_total, keep_fit / z_total,
                          retained_empty / z_total, repeated_even / z_total,
                          repeated_fit / z_total))
    require(next(rows, None) is None, "trailing rows")
    return summaries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("primary", type=Path)
    parser.add_argument("independent", type=Path)
    parser.add_argument("baseline", type=Path)
    args = parser.parse_args()
    for summary in compare(args.primary, args.independent, read_baseline(args.baseline)):
        coupling, z2, *fractions = summary
        print(coupling, z2, *fractions, sep="\t")


if __name__ == "__main__":
    main()
