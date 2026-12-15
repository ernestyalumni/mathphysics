import sys
from fractions import Fraction
from math import isqrt

F = Fraction
ZERO = F(0)
ONE = F(1)
HALF = F(1, 2)
GRID = 10 ** 12
NODE_DENOM = 1 << 40
NODE_FACTOR = 1 << 160
CASES = ("A", "B", "C", "Z")
PERIODS = (1, 2, 3, 4, 8)
EPSILONS = (
    F(0),
    F(1, 10000),
    F(1, 1000),
    F(1, 100),
    F(1, 20),
)


def clip_unit(x):
    if x < ZERO:
        return ZERO
    if x > ONE:
        return ONE
    return x


def floor_grid(x):
    return (x.numerator * GRID) // x.denominator


def ceil_grid(x):
    numerator = x.numerator * GRID
    denominator = x.denominator
    return (numerator + denominator - 1) // denominator


def format_grid(value):
    whole, fractional = divmod(value, GRID)
    return "{}.{:012d}".format(whole, fractional)


def remainder_7(modulus):
    """Remainder of y^7 modulo a monic quartic, coefficients ascending."""
    result = [ZERO] * 8
    result[7] = ONE
    for degree in range(7, 3, -1):
        coefficient = result[degree]
        if coefficient:
            shift = degree - 4
            for i in range(4):
                result[shift + i] -= coefficient * modulus[i]
            result[degree] = ZERO
    return tuple(result[:4])


def smallest_node(upper_fourth_moment):
    """Smallest M in (2^-40)*Z with M^4 >= the supplied rational."""
    scaled = upper_fourth_moment * NODE_FACTOR
    target = (
        scaled.numerator + scaled.denominator - 1
    ) // scaled.denominator

    root = isqrt(isqrt(target))
    while (root + 1) ** 4 <= target:
        root += 1
    while root ** 4 > target:
        root -= 1
    if root ** 4 < target:
        root += 1

    value = F(root, NODE_DENOM)
    if value ** 4 < upper_fourth_moment:
        raise ArithmeticError("Directed node rounding failed")
    if root and F(root - 1, NODE_DENOM) ** 4 >= upper_fourth_moment:
        raise ArithmeticError("Node was not minimal")
    return value


class Group:
    __slots__ = ("m", "lo", "hi", "pm", "pp")

    def __init__(self, moments):
        self.m = tuple(moments)
        self.lo = None
        self.hi = None
        self.pp = None

        m0, m1, m2, m3 = self.m
        if m0 == 0:
            if any(self.m):
                raise ValueError("Partially zero group with zero first moment")
            self.pm = None
            return

        determinant = m0 * m2 - m1 * m1
        if determinant < 0:
            raise ValueError("Negative moment determinant")

        if determinant > 0:
            u = (m0 * m3 - m1 * m2) / determinant
            v = (m1 * m3 - m2 * m2) / determinant
            if u < 0 or v < 0 or u * u - 4 * v < 0:
                raise ValueError("Invalid Gaussian nodes")
        else:
            node = m1 / m0
            u = 2 * node
            v = node * node

        modulus = (
            v * v,
            -2 * u * v,
            u * u + 2 * v,
            -2 * u,
            ONE,
        )
        self.pm = remainder_7(modulus)

    def set_epsilon(self, epsilon):
        denominator = ONE + epsilon
        self.lo = tuple(x / denominator for x in self.m)
        self.hi = tuple(x * denominator for x in self.m)

        if self.pm is None:
            self.pp = None
            return

        m0, m1, m2, m3 = self.m
        upper_node = smallest_node(self.hi[3])
        denominator_c = upper_node * m1 - m2
        if denominator_c:
            c = (upper_node * m2 - m3) / denominator_c
        else:
            c = upper_node * HALF

        if c < 0 or c > upper_node:
            raise ValueError("Invalid upper-witness node")

        modulus = (
            ZERO,
            -c * c * upper_node,
            c * c + 2 * c * upper_node,
            -upper_node - 2 * c,
            ONE,
        )
        self.pp = remainder_7(modulus)


def combined_moments(sector_moments, indices):
    return tuple(
        sum((sector_moments[e][k] for e in indices), ZERO)
        for k in range(4)
    )


def make_groups(sector_moments, tag):
    if tag == 0:
        index_sets = [list(range(8))]
    elif tag == 8:
        index_sets = [[e] for e in range(8)]
    else:
        index_sets = []
        for parity in (0, 1):
            index_sets.append([
                e for e in range(8)
                if (bin(e & tag).count("1") & 1) == parity
            ])
    return [
        Group(combined_moments(sector_moments, indices))
        for indices in index_sets
    ]


def infer(groups, central_b, held_m7, gaussian_exact=False):
    if central_b <= 0:
        raise ValueError("Nonpositive fourth-period normalization")

    lower_b = sum((g.lo[3] for g in groups), ZERO)
    upper_b = sum((g.hi[3] for g in groups), ZERO)
    if lower_b <= 0 or upper_b <= 0:
        raise ValueError("Degenerate fourth-moment interval")

    active = [g for g in groups if g.pm is not None]

    lower_base = ZERO
    upper_base = ZERO
    lower_numerator = ZERO
    upper_numerator = ZERO

    for group in active:
        pm = group.pm
        pp = group.pp

        for k in range(3):
            coefficient = pm[k]
            lower_base += coefficient * (
                group.lo[k] if coefficient >= 0 else group.hi[k]
            )
            coefficient = pp[k]
            upper_base += coefficient * (
                group.hi[k] if coefficient >= 0 else group.lo[k]
            )

        coefficient = pm[3]
        lower_numerator += coefficient * (
            group.lo[3] if coefficient >= 0 else group.hi[3]
        )
        coefficient = pp[3]
        upper_numerator += coefficient * (
            group.hi[3] if coefficient >= 0 else group.lo[3]
        )

    lower_numerator += lower_base
    upper_numerator += upper_base

    # This comparison deliberately precedes the plain lower division.
    if gaussian_exact and lower_numerator != held_m7:
        raise ArithmeticError("Gaussian lower numerator is not exact")

    plain_lo = clip_unit(lower_numerator / (upper_b * upper_b))
    plain_hi = clip_unit(upper_numerator / (lower_b * lower_b))

    sum_b_endpoints = lower_b + upper_b
    product_b_endpoints = lower_b * upper_b
    central_b2 = central_b * central_b
    twice_central_b = 2 * central_b

    def lower_certified(candidate):
        value = lower_base + candidate * product_b_endpoints
        shared_shift = candidate * sum_b_endpoints
        for group in active:
            coefficient = group.pm[3] - shared_shift
            value += coefficient * (
                group.lo[3] if coefficient >= 0 else group.hi[3]
            )
        return value >= 0

    def upper_certified(candidate):
        value = upper_base + candidate * central_b2
        shared_shift = candidate * twice_central_b
        for group in active:
            coefficient = group.pp[3] - shared_shift
            value += coefficient * (
                group.hi[3] if coefficient >= 0 else group.lo[3]
            )
        return value <= 0

    certified_lo = ZERO
    uncertified_hi = ONE
    for _ in range(100):
        middle = (certified_lo + uncertified_hi) * HALF
        if lower_certified(middle):
            certified_lo = middle
        else:
            uncertified_hi = middle

    uncertified_lo = ZERO
    certified_hi = ONE
    for _ in range(100):
        middle = (uncertified_lo + certified_hi) * HALF
        if upper_certified(middle):
            certified_hi = middle
        else:
            uncertified_lo = middle

    # Compare exact rational division and subdivision results before rounding.
    best_lo = max(plain_lo, certified_lo)
    best_hi = min(plain_hi, certified_hi)
    best_lo = clip_unit(best_lo)
    best_hi = clip_unit(best_hi)

    purity = held_m7 / central_b2

    if plain_lo > plain_hi or not (plain_lo <= purity <= plain_hi):
        raise ArithmeticError("Plain interval does not contain held-out purity")
    if best_lo > best_hi or not (best_lo <= purity <= best_hi):
        raise ArithmeticError("Best interval does not contain held-out purity")

    result = (
        floor_grid(plain_lo),
        ceil_grid(plain_hi),
        floor_grid(best_lo),
        ceil_grid(best_hi),
    )

    scaled_purity = purity * GRID
    if not (result[0] <= scaled_purity <= result[1]):
        raise ArithmeticError("Reported plain interval fails validation")
    if not (result[2] <= scaled_purity <= result[3]):
        raise ArithmeticError("Reported best interval fails validation")

    return result


def result_line(case, epsilon, tag, bounds):
    return "QUAD {} {} {} {} {} {} {}".format(
        case,
        epsilon,
        tag,
        format_grid(bounds[0]),
        format_grid(bounds[1]),
        format_grid(bounds[2]),
        format_grid(bounds[3]),
    )


def read_input(path):
    with open(path, "r", encoding="ascii") as handle:
        lines = handle.read().splitlines()

    if len(lines) != 160:
        raise ValueError("Input must contain exactly 160 rows")

    raw = {
        case: {period: [None] * 8 for period in PERIODS}
        for case in CASES
    }

    for row, line in enumerate(lines):
        fields = line.split()
        if len(fields) != 4:
            raise ValueError("Malformed input row")

        case = CASES[row // 40]
        within_case = row % 40
        period = PERIODS[within_case // 8]
        sector = within_case % 8

        if fields[:3] != [case, str(period), str(sector)]:
            raise ValueError("Input keys or ordering are invalid")

        value = int(fields[3])
        if case == "Z":
            if value < 0:
                raise ValueError("Negative Z trace")
        elif value <= 0:
            raise ValueError("Nonpositive power trace")

        raw[case][period][sector] = value

    return raw


def main():
    if len(sys.argv) != 2:
        raise SystemExit(2)

    raw = read_input(sys.argv[1])
    output = []

    for case in CASES:
        first_trace = sum(raw[case][1])
        if first_trace <= 0:
            raise ValueError("Ungrouped first trace must be positive")

        sector_moments = []
        for sector in range(8):
            sector_moments.append(tuple(
                F(raw[case][period][sector], first_trace ** period)
                for period in (1, 2, 3, 4)
            ))

        central_b = sum(
            (moments[3] for moments in sector_moments), ZERO
        )
        held_m7 = F(sum(raw[case][8]), first_trace ** 8)

        groups_by_tag = [
            make_groups(sector_moments, tag) for tag in range(9)
        ]

        for epsilon in EPSILONS:
            for tag in range(9):
                groups = groups_by_tag[tag]
                for group in groups:
                    group.set_epsilon(epsilon)
                bounds = infer(groups, central_b, held_m7)
                output.append(result_line(case, epsilon, tag, bounds))

    ratio = F(8, 25)
    scalar_first_trace = ONE + ratio
    scalar_moments = tuple(
        (ONE + ratio ** period) / (scalar_first_trace ** period)
        for period in (1, 2, 3, 4)
    )
    scalar_held_m7 = (
        (ONE + ratio ** 8) / (scalar_first_trace ** 8)
    )
    scalar_group = Group(scalar_moments)
    scalar_group.set_epsilon(ZERO)
    scalar_bounds = infer(
        [scalar_group],
        scalar_moments[3],
        scalar_held_m7,
        gaussian_exact=True,
    )
    output.append(result_line("S", ZERO, 0, scalar_bounds))

    if len(output) != 181:
        raise ArithmeticError("Incorrect output line count")
    sys.stdout.write("\n".join(output) + "\n")


if __name__ == "__main__":
    main()
