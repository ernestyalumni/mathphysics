"""Registered cap-two one/two-rim exact algebra fixture pilot."""
import csv
from fractions import Fraction as F
from itertools import product
import sys

from common_frame_cap1 import I, QI, QJ, Q, P, MOMENTS, REGIMES
from common_frame_recoupled import compute_moments, fixture_coefficients


K = 2
FIXTURES = (
    ("12", "flat", (I, None, None)),
    ("12", "collinear", (QI, None, None)),
    ("12", "rational", (Q, None, None)),
    ("12-13", "flat", (I, I, None)),
    ("12-13", "crossed", (QI, QJ, None)),
    ("12-13", "rational", (Q, P, None)),
)


def theta_flat(temporal):
    """Haar-magnetic full theta moment, including shared spins through 4."""
    result = F(0)
    for a, b in product(range(K+1), repeat=2):
        for j in range(abs(a-b), a+b+1, 2):
            result += ((a+1)*(b+1)*(j+1)
                       * temporal[a]**6 * temporal[b]**6 * temporal[j]**2)
    return result


def run(fp, stat_fp):
    writer = csv.writer(fp, lineterminator="\n")
    writer.writerow(("K", "regime", "subset", "fixture", "moment",
                     "numerator", "denominator"))
    stat = csv.writer(stat_fp, lineterminator="\n")
    stat.writerow(("K", "regime", "subset", "fixture", "H_nonzeros",
                   "PH_compact_nonzeros", "PH_expanded_nonzeros"))
    checks = []
    for regime in REGIMES:
        temporal, spatial = fixture_coefficients(regime, K)
        for subset, fixture, qs in FIXTURES:
            values, h_size, compact_size, projected_size = compute_moments(
                qs, K, temporal, spatial)
            for moment in MOMENTS:
                v = values[moment]
                writer.writerow((K, regime, subset, fixture, moment,
                                 v.numerator, v.denominator))
            stat.writerow((K, regime, subset, fixture, h_size,
                           compact_size, projected_size))
            if regime == "haar":
                checks.append(all(value == 1 for value in values.values()))
            if regime != "formal-formal":
                checks.append(values["M"] == values["Z"] == 1)
                if subset == "12-13" and fixture == "flat":
                    expected = theta_flat(temporal)
                    checks.append(values["U0"] == expected)
                    if regime == "formal-haar":
                        lost = 45*temporal[2]**12*temporal[4]**2
                        checks.append(lost > 0)
                        checks.append(values["U0"] > expected-lost)
            fp.flush()
            stat_fp.flush()
    print(f"registered internal controls {sum(checks)}/{len(checks)}")
    return all(checks)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: recoupled_cap2_one_two_rim.py RAW_CSV STATS_CSV")
    with open(sys.argv[1], "x", newline="") as fp:
        with open(sys.argv[2], "x", newline="") as stat_fp:
            passed = run(fp, stat_fp)
    sys.exit(0 if passed else 1)
