#!/usr/bin/env python3
"""Adjudicate independently reduced single-cut compatibility status streams."""

import argparse
from fractions import Fraction
from pathlib import Path


def read_steps(filename, cell, twist, replica, frames):
    rows = []
    for line in Path(filename).read_text().splitlines():
        tag, a, b, c, frame, witness, status = line.split()
        key = tuple(int(token) for token in (a, b, c, frame))
        if tag != "frame" or key != (cell, twist, replica, len(rows)):
            raise ValueError(f"noncanonical step in {filename}: {line}")
        if status not in {"yes", "no", "unknown"} or witness not in {"0", "1"}:
            raise ValueError(f"invalid outcome in {filename}: {line}")
        if witness == "1" and status != "no":
            raise ValueError(f"lost exact plane witness in {filename}: {line}")
        rows.append((witness == "1", status))
    if len(rows) != frames:
        raise ValueError(f"wrong number of frame records in {filename}")
    return rows


def bounds(rows):
    lower = sum(status == "yes" for status in rows)
    upper = sum(status != "no" for status in rows)
    return lower, upper


def harmonic(x, y):
    return 2 * x * y / (x + y) if x + y else Fraction(0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cell", type=int, choices=range(4))
    parser.add_argument("primary")
    parser.add_argument("independent")
    args = parser.parse_args()
    frames = 32 if args.cell == 0 else 128
    validation = 16 if args.cell == 3 else frames
    chains = {}
    fallback = False
    checks = 0
    for twist in (0, 1):
        for replica in range(4):
            name = f"c{args.cell}-t{twist}-r{replica}.rows"
            primary = read_steps(Path(args.primary) / name, args.cell, twist, replica, frames)
            independent = read_steps(Path(args.independent) / name, args.cell, twist, replica, frames)
            output = []
            for i, (left, right) in enumerate(zip(primary, independent)):
                witness, first = left
                other_witness, second = right
                if witness != other_witness:
                    raise ValueError(f"plane witness mismatch: {name} frame {i}")
                if first != "unknown" and second != "unknown":
                    if first != second:
                        raise ValueError(f"exact primary-independent mismatch: {name} frame {i}")
                    checks += i < validation
                elif i < validation:
                    if args.cell != 3:
                        raise ValueError(f"small-cell exact coverage incomplete: {name} frame {i}")
                    fallback = True
                own = first if first != "unknown" else second
                output.append((witness, own))
            chains[twist, replica] = output
    if fallback:
        chains = {key: [(witness, "no" if witness else "unknown")
                        for witness, _ in rows] for key, rows in chains.items()}
    tag = "plane-cap-only" if fallback else "independently-checked-subset"
    print(f"coverage cell={args.cell} exact_checked={checks}/{8 * validation} policy={tag}")
    fractions = {}
    for twist in (0, 1):
        sums = [0, 0]
        for replica in range(4):
            data = chains[twist, replica]
            flags, rows = zip(*data)
            total = bounds(rows)
            first, last = bounds(rows[:frames // 2]), bounds(rows[frames // 2:])
            sums[0] += total[0]
            sums[1] += total[1]
            print(f"chain {args.cell} {twist} {replica} compatible={total[0]}:{total[1]}/{frames}"
                  f" halves={first[0]}:{first[1]} {last[0]}:{last[1]}"
                  f" pure_plane={sum(flags)}/{frames}")
        fractions[twist] = tuple(Fraction(total, 4 * frames) for total in sums)
    lower, upper = (harmonic(fractions[0][i], fractions[1][i]) for i in range(2))
    if args.cell == 0:
        prediction = "match" if lower == upper == 1 else "miss"
    elif args.cell == 1:
        prediction = "match" if lower > Fraction(7, 10) else "miss"
    elif args.cell == 3:
        if upper < Fraction(1, 4):
            prediction = "match"
        elif lower > Fraction(1, 4):
            prediction = "miss"
        else:
            prediction = "unresolved"
    else:
        prediction = "diagnostic"
    print(f"descriptive_harmonic cell={args.cell} interval=[{lower},{upper}]"
          f" decimal=[{float(lower):.7f},{float(upper):.7f}] prediction={prediction}")


if __name__ == "__main__":
    main()
