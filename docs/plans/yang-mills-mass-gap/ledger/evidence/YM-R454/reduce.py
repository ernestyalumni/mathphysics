#!/usr/bin/env python3
"""Compare the two R454 sector streams and bound purity under directed errors."""

import argparse
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product
from math import isqrt
from pathlib import Path
import sys


PERIODS = (1, 2, 3, 4, 8)
EARLIER = (1, 2, 3)
T = 4
CASES = ("A", "B", "C", "Z")
SECTORS = tuple(range(8))
ERRORS = (Fraction(0), Fraction(1, 10000), Fraction(1, 1000), Fraction(1, 100), Fraction(1, 20))
DIGITS = 15
GRID = 10**DIGITS
SCALAR = (SECTORS,)
RESOLVED = tuple((sector,) for sector in SECTORS)
CUTS = {
    cut: tuple(tuple(e for e in SECTORS if (e & cut).bit_count() % 2 == parity)
               for parity in (0, 1))
    for cut in SECTORS[1:]
}
GROUPINGS = {"scalar": SCALAR, **{f"cut{cut}": groups for cut, groups in CUTS.items()},
             "resolved": RESOLVED}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_rows(path):
    data = {}
    with path.open(encoding="ascii") as source:
        line_no = 0
        for case in CASES:
            case_rows = {}
            for period in PERIODS:
                values = []
                for sector in SECTORS:
                    line_no += 1
                    fields = source.readline().split()
                    expected = (case, str(period), str(sector))
                    require(len(fields) == 4 and tuple(fields[:3]) == expected,
                            f"{path}:{line_no}: expected row {' '.join(expected)} INTEGER")
                    token = fields[3]
                    require(token.isascii() and token.isdecimal(),
                            f"{path}:{line_no}: expected an unsigned decimal integer")
                    value = int(token)
                    require(value > 0 or case == "Z", f"{path}:{line_no}: zero is allowed only in case Z")
                    values.append(value)
                case_rows[period] = tuple(values)
            data[case] = case_rows
        require(not source.readline(), f"{path}:{line_no + 1}: extra row")
    return data


def compare(first, second):
    for case, period, sector in product(CASES, PERIODS, SECTORS):
        require(first[case][period][sector] == second[case][period][sector],
                f"case {case}, period {period}, sector {sector}: exact readers disagree")


def grouped(data, groups):
    return {period: tuple(sum(data[period][e] for e in block) for block in groups)
            for period in PERIODS}


@dataclass(frozen=True)
class Bound:
    lo: Fraction
    hi: Fraction

    def __add__(self, other):
        return Bound(self.lo + other.lo, self.hi + other.hi)


ZERO = Bound(Fraction(0), Fraction(0))


def integer_root_floor(value, degree):
    if degree == 1:
        return value
    if degree == 2:
        return isqrt(value)
    if value == 0:
        return 0
    lo = 0
    hi = 1 << ((value.bit_length() + degree - 1) // degree)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**degree <= value:
            lo = mid
        else:
            hi = mid
    return lo


def root_bounds(value, degree):
    require(value >= 0 and degree in (1, 2, 3), "unsupported directed root")
    numerator = value.numerator * GRID**degree
    denominator = value.denominator
    units = integer_root_floor(numerator // denominator, degree)
    lo = Fraction(units, GRID)
    hi = lo if units**degree * denominator == numerator else Fraction(units + 1, GRID)
    require(lo**degree <= value <= hi**degree and hi - lo <= Fraction(1, GRID),
            "directed root verification failed")
    return Bound(lo, hi)


def radicands(data, s, factor):
    """Radicands for (1), including its common denominator, with outward input errors."""
    diff = T - s
    total_upper = sum(data[T]) * factor
    require(total_upper > 0, "ordinary normalization must be positive")
    values = []
    for numerator, denominator in zip(data[T], data[s]):
        if numerator == 0:
            values.append(Fraction(0))
            continue
        require(denominator > 0, "positive period-t block has zero earlier-period trace")
        lower_t = numerator / factor
        upper_s = denominator * factor
        values.append(lower_t**(2 * T - s) / (upper_s**T * total_upper**(2 * diff)))
    return tuple(values)


def interpolate(data, s, factor):
    result = ZERO
    current = radicands(data, s, factor)
    exact = radicands(data, s, Fraction(1))
    diff = T - s
    loss_power = 2 * T + 3 * diff
    for observed, original in zip(current, exact):
        require(observed * factor**loss_power == original,
                "symmetric input loss disagrees with the prescribed outward factor")
        result += root_bounds(observed, diff)
    return result


def collision_budget(data, factor):
    total_upper = sum(data[T]) * factor
    require(total_upper > 0, "ordinary normalization must be positive")
    best = interpolation = Fraction(0)
    for earlier, later in zip(data[T // 2], data[T]):
        if later == 0:
            continue
        require(earlier > 0, "positive period-t block has zero half-period trace")
        a_upper = earlier * factor
        b_lower = later / factor
        deficit = a_upper**2 - b_lower
        require(deficit >= 0, "R449 period enclosure contradicts positive-transfer ordering")
        collision = b_lower**2 - deficit**2 / 2
        cubic = b_lower**3 / a_upper**2
        best += max(Fraction(0), collision, cubic)
        interpolation += cubic
    return best / total_upper**2, interpolation / total_upper**2


def check_positive_moments(data, label):
    membership = tuple(value > 0 for value in data[T])
    require(sum(data[T]) > 0 and
            all(tuple(value > 0 for value in data[period]) == membership for period in PERIODS),
            f"{label}: positive spectrum has inconsistent support")
    for a, b, c in combinations(PERIODS, 3):
        require(all(y**(c - a) <= x**(c - b) * z**(b - a)
                    for x, y, z in zip(data[a], data[b], data[c])),
                f"{label}: exact sector moments are not log-convex at {a},{b},{c}")
    require(all(0 < sum(data[period]) for period in PERIODS)
            and sum(data[2 * T]) <= sum(data[T])**2,
            f"{label}: invalid ordinary period-eight purity")


def check_earlier_order(data, label):
    exact_radicands = {s: radicands(data, s, Fraction(1)) for s in EARLIER}
    total = sum(data[T])
    for s in EARLIER:
        diff = T - s
        require(all(radicand <= Fraction(later, total**2)**diff
                    for radicand, later in zip(exact_radicands[s], data[2 * T])),
                f"{label}: earlier-period bound exceeds exact period eight at s={s}")
    latest_strict = False
    for a, b in zip(EARLIER, EARLIER[1:]):
        pairs = tuple((x**(T - b), y**(T - a)) for x, y in zip(exact_radicands[a], exact_radicands[b]))
        require(all(left <= right for left, right in pairs),
                f"{label}: exact secant monotonicity failed at {a},{b}")
        if b == EARLIER[-1]:
            latest_strict = any(left < right for left, right in pairs)
    return latest_strict


def check_refinement(data, parent, children, s, intervals, label):
    """Check the weighted-ratio Jensen equality criterion before any rounding."""
    child_ids = tuple(tuple(index for index, block in enumerate(children)
                            if frozenset(block) <= frozenset(group)) for group in parent)
    require(sorted(index for ids in child_ids for index in ids) == list(range(len(children))),
            f"{label}: malformed group refinement")
    coarse = grouped(data, parent)
    fine = grouped(data, children)
    strict = False
    for i, ids in enumerate(child_ids):
        earlier = coarse[s][i]
        later = coarse[T][i]
        require(earlier == sum(fine[s][j] for j in ids) and later == sum(fine[T][j] for j in ids),
                f"{label}: group totals are not preserved")
        if earlier:
            # Positive child ratios differ from the weighted parent ratio
            # exactly in the strict case of x^((8-s)/(4-s)) Jensen.
            strict |= any(fine[T][j] * earlier != later * fine[s][j] for j in ids if fine[s][j])
    parent_bound, child_bound = intervals
    if strict:
        require(child_bound.hi > parent_bound.lo,
                f"{label}: rounded enclosure contradicts strict refinement")
    else:
        require(max(parent_bound.lo, child_bound.lo) <= min(parent_bound.hi, child_bound.hi),
                f"{label}: rounded enclosure contradicts exact refinement equality")
    return strict


def synthetic_cone():
    # One positive eigenvalue value per occupied block, with multiplicities.
    spectrum = {0: (2, 2), 3: (3,), 5: (1, 1, 1)}
    data = {period: tuple(sum(value**period for value in spectrum.get(e, ()))
                          for e in SECTORS) for period in PERIODS}
    check_positive_moments(data, "synthetic cone")
    resolved = grouped(data, RESOLVED)
    scalar = grouped(data, SCALAR)
    target = Fraction(sum(data[2 * T]), sum(data[T])**2)
    for s in EARLIER:
        power = T - s
        require(all(exact == Fraction(later, sum(data[T])**2)**power
                    for exact, later in zip(radicands(resolved, s, Fraction(1)), data[2 * T])),
                "equal-eigenvalue block did not saturate interpolation")
        eq = interpolate(resolved, s, Fraction(1))
        require(eq.lo <= target <= eq.hi, "synthetic cone period-eight bracket failed")
        raw = radicands(scalar, s, Fraction(1))[0]
        require(raw < target**power, "synthetic mixed scalar block did not lose information")
    print(f"fixture=equal_positive_eigenvalues resolved_equality=pass "
          f"scalar_strict=pass purity_exact={target}")


def threshold_bracket():
    term = Fraction(1)
    value = term
    for k in range(1, 24):
        term *= Fraction(-1, 45 * k)
        value += term
    return Bound(value, value - term / (45 * 24))


def threshold_status(value, bracket):
    if value >= bracket.hi:
        return "certified"
    if value > bracket.lo:
        return "unresolved_threshold_rounding"
    return "uncertified"


def lower_text(value):
    units = value.numerator * GRID // value.denominator
    whole, tail = divmod(units, GRID)
    return f"{whole}.{tail:0{DIGITS}d}"


def best_cut(values):
    maximum = max(values[name].lo for name in GROUPINGS if name.startswith("cut"))
    names = tuple(name[3:] for name in GROUPINGS
                  if name.startswith("cut") and values[name].lo == maximum)
    return maximum, ",".join(names)


def period_rank(values):
    levels = {}
    for s, endpoint in values.items():
        levels.setdefault(endpoint, []).append(str(s))
    return ">".join("=".join(levels[value]) for value in sorted(levels, reverse=True))


def evaluate(case, data, threshold):
    groups = {name: grouped(data, blocks) for name, blocks in GROUPINGS.items()}
    strict_latest = False
    for name, periods in groups.items():
        check_positive_moments(periods, f"{case}/{name}")
        strict = check_earlier_order(periods, f"{case}/{name}")
        if name == "resolved":
            strict_latest = strict
    exact_purity = Fraction(sum(data[2 * T]), sum(data[T])**2)
    print(f"case={case} exact_period8_purity={exact_purity} "
          f"purity_lower={lower_text(exact_purity)} "
          f"threshold={threshold_status(exact_purity, threshold)} "
          f"strict_latest_s_resolved={str(strict_latest).lower()}")

    for epsilon in ERRORS:
        factor = 1 + epsilon
        by_s = {s: {name: interpolate(periods, s, factor) for name, periods in groups.items()}
                for s in EARLIER}
        if epsilon == 0:
            for s, values in by_s.items():
                for name, cut_groups in GROUPINGS.items():
                    if not name.startswith("cut"):
                        continue
                    check_refinement(data, SCALAR, cut_groups, s, (values["scalar"], values[name]),
                                     f"{case}/s{s}/scalar-{name}")
                    check_refinement(data, cut_groups, RESOLVED, s, (values[name], values["resolved"]),
                                     f"{case}/s{s}/{name}-resolved")

        collisions = {}
        for name, periods in groups.items():
            lower, interp = collision_budget(periods, factor)
            require(by_s[2][name].lo <= interp <= by_s[2][name].hi and lower >= interp
                    and lower <= exact_purity,
                    f"{case}/{name}: half-period R449 interpolation or period-eight check failed")
            collisions[name] = Bound(lower, lower)
        require(all(collisions["scalar"].lo <= collisions[name].lo <= collisions["resolved"].lo
                    for name in GROUPINGS if name.startswith("cut")),
                f"{case}: R449 exact grouping order failed")

        if case == "Z" and epsilon == 0:
            require(exact_purity == 1 and all(value == Bound(Fraction(1), Fraction(1))
                                              for values in by_s.values() for value in values.values())
                    and all(value.lo == 1 for value in collisions.values()),
                    "constant case did not give exact unity for all choices")
        selected = {"scalar": {}, "one_cut": {}, "resolved": {}}
        for s, values in by_s.items():
            scalar = values["scalar"].lo
            one_cut, cuts = best_cut(values)
            resolved = values["resolved"].lo
            require(max(scalar, one_cut, resolved) <= exact_purity,
                    f"{case}/s{s}: directed interpolation exceeded the exact period-eight purity")
            selected["scalar"][s] = scalar
            selected["one_cut"][s] = one_cut
            selected["resolved"][s] = resolved
            print(f"case={case} eps={epsilon} s={s} scalar_lower={lower_text(scalar)} "
                  f"best_cut_lower={lower_text(one_cut)} cut_masks={cuts} "
                  f"resolved_lower={lower_text(resolved)} "
                  f"resolved_threshold={threshold_status(resolved, threshold)}")

        best_collision, collision_cuts = best_cut(collisions)
        combined_resolved = max(collisions["resolved"].lo, *selected["resolved"].values())
        combined = max(combined_resolved, *(endpoint for name in ("scalar", "one_cut")
                                           for endpoint in selected[name].values()))
        print(f"case={case} eps={epsilon} r449_scalar={lower_text(collisions['scalar'].lo)} "
              f"r449_best_cut={lower_text(best_collision)} r449_cut_masks={collision_cuts} "
              f"r449_resolved={lower_text(collisions['resolved'].lo)} "
              f"combined_resolved={lower_text(combined_resolved)} "
              f"combined_any_group={lower_text(combined)} "
              f"combined_threshold={threshold_status(combined, threshold)} "
              f"scalar_s_rank={period_rank(selected['scalar'])} "
              f"one_cut_s_rank={period_rank(selected['one_cut'])} "
              f"resolved_s_rank={period_rank(selected['resolved'])}")
    return strict_latest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path, help="registered electric-character sector rows")
    parser.add_argument("second", type=Path, help="independent configuration-quotient sector rows")
    args = parser.parse_args()
    first = read_rows(args.first)
    second = read_rows(args.second)
    compare(first, second)
    require(all(row == (2**(12 * period),) + (0,) * 7 for period, row in first["Z"].items()),
            "case Z is not the registered one-state constant operator")
    print("rows=160 readers=equal constant_sector_rows=pass")
    synthetic_cone()
    threshold = threshold_bracket()
    latest = []
    for case in CASES:
        strict_latest = evaluate(case, first[case], threshold)
        if case != "Z" and strict_latest:
            latest.append(case)
    print(f"prediction=strict_latest_s_in_at_least_one_nonconstant_case "
          f"outcome={'pass' if latest else 'miss'} cases={','.join(latest) if latest else '-'}")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        raise SystemExit(2) from error
