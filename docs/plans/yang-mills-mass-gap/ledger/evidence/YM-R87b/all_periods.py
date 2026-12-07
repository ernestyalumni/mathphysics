"""Certify the mixed thermal trace defect for every positive integer period."""
from math import isqrt
from pathlib import Path
import re
import sys

SCALE = 10**40
INPUT_SCALE = 10**12


def ceil_div(a, b):
    return (a + b - 1) // b


def scaled_powers(rate, end, round_up):
    values = [SCALE]
    for _ in range(end):
        product = values[-1] * rate
        values.append(ceil_div(product, SCALE) if round_up else product // SCALE)
    return values


def trace_bounds(s, lx, end, evidence):
    pattern = rf's={s} lx={lx} sector=(\d+) lower_x1e12=(\d+) upper_x1e12=(\d+)'
    rows = [tuple(map(int, match)) for match in re.findall(pattern, evidence)]
    expected_tags = list(range(1, 8)) if lx == 1 else [1, 3, 7]
    assert sorted(tag for tag, _, _ in rows) == expected_tags
    moment = re.search(rf's={s} lx={lx} z1=\d+ z2=\d+ u1_upper_x1e12=\d+ u2_upper_x1e12=(\d+)', evidence)
    remainder = int(moment[1]) * (SCALE // INPUT_SCALE)
    lower = [SCALE] * (end + 1)
    upper = lower.copy()
    for tag, low, high in rows:
        assert 0 < low <= high < INPUT_SCALE
        copies = 1 if lx == 1 or tag == 7 else 3
        x = low * (SCALE // INPUT_SCALE)
        y = high * (SCALE // INPUT_SCALE)
        remainder -= copies * (x * x // SCALE)
        for t, value in enumerate(scaled_powers(x, end, False)):
            lower[t] += copies * value
        for t, value in enumerate(scaled_powers(y, end, True)):
            upper[t] += copies * value
    assert remainder >= 0
    rate = min(SCALE, isqrt(remainder * SCALE) + 1)
    powers = scaled_powers(rate, end, True)
    for t in range(2, end + 1):
        upper[t] += ceil_div(remainder * powers[t - 2], SCALE)
    return lower, upper, remainder


def intervals(values):
    runs = []
    for value in values:
        if runs and runs[-1][1] + 1 == value:
            runs[-1][1] = value
        else:
            runs.append([value, value])
    return runs


def main(exact_path, orbit_path):
    exact = Path(exact_path).read_text()
    orbits = Path(orbit_path).read_text()
    for s in (2, 3, 4, 5, 8):
        row = re.search(rf'^s={s} direct-orbit and cycle traces identical, D1 sign -1, .*?all m >= (\d+) negative', orbits, re.M)
        assert row and f's={s} D1_sign=Less' in exact
        cutoff = int(row[1])
        b, bu, br = trace_bounds(s, 1, 2 * cutoff, exact)
        c, cu, cr = trace_bounds(s, 2, 2 * cutoff, exact)
        unresolved = []
        positive = []
        for m in range(2, cutoff):
            # Four numerator factors and five denominator factors, each scaled by SCALE.
            if cu[m]**2 * bu[2*m]**2 * SCALE < c[2*m] * b[m]**4:
                continue
            if c[m]**2 * b[2*m]**2 * SCALE > cu[2*m] * bu[m]**4:
                positive.append(m)
            else:
                unresolved.append(m)
        assert not unresolved, f'unresolved at s={s}: {intervals(unresolved)}'
        print(f's={s} upper bulk second moments in units of 1e-10: {ceil_div(br, 10**30)}, {ceil_div(cr, 10**30)}; positive {intervals(positive)}; all other positive integer periods negative')


if __name__ == '__main__':
    main(*sys.argv[1:])
