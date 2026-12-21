"""D0c directed physical coefficient specialization of frozen D0b.

The exact algebra engine is unchanged. Central coefficient rounding is
separately enclosed, and all six moments are calculated over rational
central matrix moment functionals. A uniform signed-density perturbation
bound converts the raw rationals to enclosures for cap-one physical moments.
"""
import csv
from fractions import Fraction as F
from math import factorial
import sys

import common_frame_three_rim_cap1 as engine


BETA = F(11949, 5000)
X = BETA/2
GRID = 10**20
DELTA = F(2, GRID)
REGIME = "physical"
ERROR = 6*8*DELTA*5**5 + 5**6*((1+285*DELTA)**11-1)


def series_term(n, k):
    return X**(n+2*k)/(factorial(k)*factorial(n+k+1))


def series_bounds(n):
    lower = sum(series_term(n, k) for k in range(49))
    remainder = series_term(n, 49)/(1-X*X/(50*(51+n)))
    return lower, lower+remainder


def bessel_grid():
    d_lo, d_hi = series_bounds(0)
    result = [(F(1), F(1), F(1))]
    for n in range(1, 9):
        s_lo, s_hi = series_bounds(n)
        lower, upper = s_lo/d_hi, s_hi/d_lo
        scaled = lower*GRID
        rounded = F(scaled.numerator//scaled.denominator, GRID)
        if not (0 < rounded <= lower <= upper <= rounded+DELTA):
            raise ValueError(f"coefficient grid bound failed at n={n}")
        if not upper-lower < F(1, GRID):
            raise ValueError(f"coefficient interval too wide at n={n}")
        result.append((lower, upper, rounded))
    return tuple(result)


def fraction_fields(value):
    return value.numerator, value.denominator


def install_coefficients(table):
    rounded = tuple(row[2] for row in table)

    def central_coefficient(regime, law, n):
        if n == 0:
            return F(1)
        if law == "rotation":
            return F(0)
        if regime != REGIME or law not in ("time", "space"):
            raise ValueError((regime, law, n))
        if n > 8:
            raise ValueError("central degree outside registered coefficient table")
        return rounded[n]

    # The D0b sparse spin engine only reads the central coefficients
    # through this imported global. Its source and contractions are unchanged.
    engine.central_coefficient = central_coefficient


def normalized_interval(numerator_lo, numerator_hi, denominator_lo,
                        denominator_hi, shift=0):
    if denominator_lo <= 0 or denominator_hi < denominator_lo:
        raise ValueError("invalid positive denominator")
    quotients = tuple(n/d for n in (numerator_lo, numerator_hi)
                      for d in (denominator_lo, denominator_hi))
    return min(quotients)+shift, max(quotients)+shift


def ratio_intervals(values):
    m = values["M"]
    mlo, mhi = m-ERROR, m+ERROR
    if mlo <= 0:
        raise ValueError("mean interval not strictly positive")
    d_lo, d_hi = mlo*mlo, mhi*mhi
    result = {"M": (mlo, mhi), "M2": (d_lo, d_hi)}
    for name, numerator in (("e_open", values["U"]),
                            ("e_closed", values["U0"]),
                            ("u", values["Z"])):
        result[name] = normalized_interval(numerator-ERROR,
                                           numerator+ERROR,
                                           d_lo, d_hi, -1)
    for name, numerator in (("w_total", values["V"]-values["U"]-values["Z"]),
                            ("w_invariant", values["V0"]-values["U0"]-values["Z"])):
        result[name] = normalized_interval(numerator-3*ERROR,
                                           numerator+3*ERROR,
                                           d_lo, d_hi, 1)
    t = values["V"]-values["U"]
    result["t"] = normalized_interval(t-2*ERROR, t+2*ERROR, d_lo, d_hi)
    return result


def run(coeff_fp, raw_fp, ratio_fp):
    table = bessel_grid()
    coeff_writer = csv.writer(coeff_fp, lineterminator="\n")
    coeff_writer.writerow(("n", "lower_num", "lower_den", "upper_num",
                           "upper_den", "rounded_num", "rounded_den"))
    for n, (lo, hi, rounded) in enumerate(table):
        coeff_writer.writerow((n, *fraction_fields(lo), *fraction_fields(hi),
                               *fraction_fields(rounded)))
    coeff_fp.flush()
    install_coefficients(table)

    raw_writer = csv.writer(raw_fp, lineterminator="\n")
    raw_writer.writerow(("K", "regime", "subset", "fixture", "moment",
                         "numerator", "denominator"))
    ratio_writer = csv.writer(ratio_fp, lineterminator="\n")
    ratio_writer.writerow(("K", "regime", "subset", "fixture", "quantity",
                           "lower_num", "lower_den", "upper_num", "upper_den"))
    rows = {}
    checks = [table[1][1] < F(493, 1000), ERROR < F(1, 10**12)]
    for subset, fixture, qs in engine.FIXTURES:
        values = engine.compute_row(qs, REGIME)
        rows[subset, fixture] = values
        for moment in engine.MOMENTS:
            raw_writer.writerow((1, REGIME, subset, fixture, moment,
                                 *fraction_fields(values[moment])))
        bounds = ratio_intervals(values)
        checks.append(bounds["M"][0] > F(1, 8))
        for key, (lo, hi) in bounds.items():
            ratio_writer.writerow((1, REGIME, subset, fixture, key,
                                   *fraction_fields(lo), *fraction_fields(hi)))
            if key not in ("M", "M2"):
                checks.append(hi-lo < F(1, 10**6))
        raw_fp.flush()
        ratio_fp.flush()
        if fixture.endswith(("-conj", "-swap")):
            source = fixture.rsplit("-", 1)[0]
            checks.append(values == rows[subset, source])
    print(f"raw error numerator={ERROR.numerator}")
    print(f"raw error denominator={ERROR.denominator}")
    print(f"registered controls {sum(checks)}/{len(checks)}")
    return all(checks)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit("usage: common_frame_three_rim_physical.py COEFF_CSV RAW_CSV RATIO_CSV")
    with open(sys.argv[1], "x", newline="") as coeff_fp:
        with open(sys.argv[2], "x", newline="") as raw_fp:
            with open(sys.argv[3], "x", newline="") as ratio_fp:
                passed = run(coeff_fp, raw_fp, ratio_fp)
    sys.exit(0 if passed else 1)
