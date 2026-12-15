#!/usr/bin/env python3
"""Exact grid enclosures for the registered R467a one-open-square Jacobi matrix."""

import argparse
from functools import cache
from math import gcd, isqrt
import sys


B_VALUES = (2, 4, 8, 16, 32, 64)
CAP_FACTORS = (1, 2, 3, 4, 6, 24)
LEVELS = range(3)
GRID = 10**10
FINITE_UPPER = 128 * GRID
TAIL_UPPER = 16 * GRID


def require(condition, message):
    if not condition:
        raise ValueError(message)


def inertia_counter(b, cap, twice_terminal_shift=0):
    """Return (strict negatives, zeros) of the capped matrix minus a grid energy."""
    u = b**4
    # Grid energies are index*b^2/GRID. A common factor can be
    # removed even when the terminal shift is a half-integer.
    common = gcd(b**2, GRID // 2)
    multiplier = GRID // common
    energy_unit = b**2 // common
    diagonals = [multiplier * (2 * n * (n + 2) + u) for n in range(cap + 1)]
    diagonals[-1] -= (multiplier // 2) * twice_terminal_shift
    off_diagonal_squared = (multiplier * (u // 2))**2

    @cache
    def inertia(index):
        energy = index * energy_unit
        predecessor = 1
        current = diagonals[0] - energy
        previous_positive = current >= 0
        strict_negatives = int(current < 0)
        for diagonal in diagonals[1:]:
            following = (diagonal - energy) * current - off_diagonal_squared * predecessor
            if following:
                positive = following > 0
                strict_negatives += int(positive != previous_positive)
                previous_positive = positive
            predecessor, current = current, following
        # All off-diagonals are nonzero. Interior zeros are bracketed
        # by opposite signs, and a terminal zero is a simple eigenvalue.
        return strict_negatives, int(current == 0)

    return inertia


def position(inertia, index, level):
    """Sign of the ordered eigenvalue minus the grid energy."""
    negatives, zeros = inertia(index)
    if level < negatives:
        return -1
    if zeros and level == negatives:
        return 0
    return 1


def enclose_level(inertia, level, label):
    lo, hi = 0, FINITE_UPPER
    at_lo = position(inertia, lo, level)
    at_hi = position(inertia, hi, level)
    require(at_lo >= 0 and at_hi <= 0, f"{label}, level {level}: finite search range failed")
    if at_lo == 0:
        return lo, lo
    if at_hi == 0:
        return hi, hi
    while hi - lo > 1:
        mid = (lo + hi) // 2
        relation = position(inertia, mid, level)
        if relation == 0:
            return mid, mid
        if relation > 0:
            lo = mid
        else:
            hi = mid
    require(position(inertia, lo, level) > 0 and position(inertia, hi, level) < 0,
            f"{label}, level {level}: final finite endpoints have wrong inertia")
    return lo, hi


def capped_intervals(inertia, label):
    negative_at_zero, _ = inertia(0)
    below_top, equal_top = inertia(FINITE_UPPER)
    require(negative_at_zero == 0 and below_top + equal_top >= len(LEVELS),
            f"{label}: finite inertia does not certify the registered search range")
    values = tuple(enclose_level(inertia, j, label) for j in LEVELS)
    for j, (lo, hi) in enumerate(values):
        left = position(inertia, lo, j)
        right = position(inertia, hi, j)
        require((lo == hi and left == right == 0)
                or (hi == lo + 1 and left > 0 and right < 0),
                f"{label}, level {j}: noncanonical closed grid interval")
    return values


def full_intervals(b, remote_cap, remote, remote_inertia):
    u = b**4
    emax = 16 * b**2
    d = u + 2 * (remote_cap + 1) * (remote_cap + 3) - emax
    discriminant = d**2 - u**2
    require(d > u and discriminant > 0, f"b={b}: omitted half-line is outside its positive domain")
    root_floor = isqrt(discriminant)
    require(root_floor**2 <= discriminant < (root_floor + 1)**2,
            f"b={b}: invalid integer square-root floor")
    twice_shift = d - root_floor
    require(0 < twice_shift <= u, f"b={b}: terminal correction is outside its form domain")
    corrected_inertia = inertia_counter(b, remote_cap, twice_shift)
    corrected = capped_intervals(corrected_inertia, f"b={b}, shifted cap {remote_cap}")

    values = []
    for level, ((lo, _), (_, hi)) in enumerate(zip(corrected, remote)):
        require(0 <= lo <= hi < TAIL_UPPER, f"b={b}, level {level}: full endpoint outside tail domain")
        left_negatives, _ = corrected_inertia(lo)
        right_negatives, right_zeros = remote_inertia(hi)
        require(left_negatives <= level < right_negatives + right_zeros,
                f"b={b}, level {level}: full comparison endpoint inertia failed")
        values.append((lo, hi))
    return tuple(values)


def overlap_status(lo, hi, goal_lo, goal_hi):
    if goal_lo <= lo and hi <= goal_hi:
        return "pass"
    if hi < goal_lo or lo > goal_hi:
        return "miss"
    return "unresolved"


def prediction_diagnostics(b, capped, full):
    if b < 16:
        return
    targets = (3, 7, 11)
    oscillator = tuple(overlap_status(lo, hi, target * GRID - GRID // 20, target * GRID + GRID // 20)
                       for (lo, hi), target in zip(full, targets))
    finite_lo, finite_hi = capped[b][0]
    full_lo, full_hi = full[0]
    delta_lo = max(0, finite_lo - full_hi)
    delta_hi = finite_hi - full_lo
    rise = "pass" if delta_lo >= GRID else "miss" if delta_hi < GRID else "unresolved"
    six_cap = []
    tolerance = GRID // 10**7
    for (ritz_lo, ritz_hi), (full_lo, full_hi) in zip(capped[6 * b], full):
        six_cap.append(overlap_status(max(0, ritz_lo - full_hi), ritz_hi - full_lo, 0, tolerance))
    print(f"prediction b={b} full_oscillator={'/'.join(oscillator)} "
          f"b_cap_ground_rise_ge_1={rise} six_b_agreement={'/'.join(six_cap)}", file=sys.stderr)


def case(b):
    require(b > 0 and b % 2 == 0, "registered scale and arithmetic require positive even b")
    capped = {}
    previous = None
    remote_inertia = None
    for factor in CAP_FACTORS:
        cap = factor * b
        remote_inertia = inertia_counter(b, cap)
        values = capped_intervals(remote_inertia, f"b={b}, cap {cap}")
        if previous is not None:
            require(all(lo <= older_lo and hi <= older_hi
                        for (lo, hi), (older_lo, older_hi) in zip(values, previous)),
                    f"b={b}, cap {cap}: Ritz endpoint monotonicity failed")
        previous = values
        capped[cap] = values

    remote_cap = CAP_FACTORS[-1] * b
    full = full_intervals(b, remote_cap, capped[remote_cap], remote_inertia)
    require(all(ritz[1] >= comparison[0] for intervals in capped.values()
                for ritz, comparison in zip(intervals, full)),
            f"b={b}: a Ritz endpoint contradicts the full lower bound")
    prediction_diagnostics(b, capped, full)
    return (*capped.items(), ("F", full))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    rows = [("LEV", b, cap, level, lo, hi) for b in B_VALUES for cap, values in case(b)
            for level, (lo, hi) in enumerate(values)]
    require(len(rows) == 126, "wrong registered row count")
    for row in rows:
        print(*row)


if __name__ == "__main__":
    try:
        main()
    except ValueError as error:
        print(f"error: {error}", file=sys.stderr)
        raise SystemExit(2) from error
