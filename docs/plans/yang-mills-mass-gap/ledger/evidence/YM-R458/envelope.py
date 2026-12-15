#!/usr/bin/env python3
"""Directed sharp two-trace envelope on the R458 calibration grid."""

import argparse
from fractions import Fraction
from itertools import product
from pathlib import Path


CASES = "ABCZ"
PERIODS = (1, 2, 3, 4, 8)
SECTORS = range(8)
ERRORS = tuple(Fraction(x) for x in ("0", "1/10000", "1/1000", "1/100", "1/20"))
DECIMAL_SCALE = 10**12
WIDTH = Fraction(1, 10**14)


def read_moments(path):
    expected = list(product(CASES, PERIODS, SECTORS))
    keys = []
    moments = {}
    for line in path.read_text(encoding="ascii").splitlines():
        case, period, sector, value = line.split()
        key = case, int(period), int(sector)
        value = int(value)
        if value < 0 or (not value and case != "Z"):
            raise ValueError(f"invalid moment {key}: {value}")
        keys.append(key)
        moments[key] = value
    if keys != expected:
        raise ValueError("missing, extra, or out-of-order moment")
    return moments


def block_masks(mask):
    if mask == 0:
        return (tuple(SECTORS),)
    if mask == 8:
        return tuple((e,) for e in SECTORS)
    parity = {
        bit: tuple(e for e in SECTORS if ((mask & e).bit_count() % 2) == bit)
        for bit in (0, 1)
    }
    return parity[0], parity[1]


def equal_entries(y, degree):
    lo, hi = 1, 2
    while hi**degree * y <= 1:
        lo, hi = hi, 2 * hi
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid**degree * y <= 1:
            lo = mid
        else:
            hi = mid
    return lo


def normalized_purity(k, zt):
    return (k + zt**2) / (k + zt)**2


def block_purity(s, t, y):
    if not 0 < y <= 1:
        raise ValueError("inconsistent normalized block moment")
    gap = t - s
    k = equal_entries(y, gap)
    if y * k**gap == 1:
        result = Fraction(1, k)
        return result, result
    lo, hi = Fraction(0), Fraction(1)
    for _ in range(128):
        mid = (lo + hi) / 2
        residual = (k + mid**t)**s - y * (k + mid**s)**t
        if residual == 0:
            lo = hi = mid
            break
        if residual > 0:
            lo = mid
        else:
            hi = mid
    return normalized_purity(k, hi**t), normalized_purity(k, lo**t)


def resolve(s, t, eps, before, target):
    factor = 1 + eps
    total_upper = factor * sum(target)
    if total_upper <= 0:
        raise ValueError("no positive weight at target period")
    end_lo = end_hi = Fraction(0)
    for a, b in zip(before, target, strict=True):
        if b == 0:
            if a != 0:
                raise ValueError("zero target mass with positive source mass")
            continue
        b_lower = b / factor
        a_upper = a * factor
        y = b_lower**s / a_upper**t
        low, high = block_purity(s, t, y)
        p2 = (b_lower / (total_upper - b * factor + b_lower))**2
        end_lo += p2 * low
        end_hi += p2 * high
    if not 0 <= end_lo <= end_hi <= 1 or end_hi - end_lo >= WIDTH:
        raise ValueError("invalid or insufficiently narrow envelope")
    return end_lo


def emit(case, s, eps, mask, endpoint):
    print("ENV", case, s, eps, mask, endpoint * DECIMAL_SCALE // 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("moments", type=Path)
    args = parser.parse_args()
    moments = read_moments(args.moments)
    t = 4
    for case, s, eps, mask in product(CASES, (1, 2, 3), ERRORS, range(9)):
        groups = block_masks(mask)
        before = [sum(moments[case, s, e] for e in group) for group in groups]
        target = [sum(moments[case, t, e] for e in group) for group in groups]
        emit(case, s, eps, mask, resolve(s, t, eps, before, target))
    ratio = Fraction(8, 25)
    emit("S", 3, Fraction(0), 0, resolve(3, 4, Fraction(0), (1 + ratio**3,), (1 + ratio**4,)))


if __name__ == "__main__":
    main()
