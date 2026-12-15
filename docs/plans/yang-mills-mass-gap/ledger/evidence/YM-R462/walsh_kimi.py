#!/usr/bin/env python3
import sys
from fractions import Fraction
from math import isqrt

CASES = ("A", "B", "C", "Z")
PERIODS = (1, 2, 3, 4)
EPSILONS = (
    ("0", Fraction(0)),
    ("1/10000", Fraction(1, 10000)),
    ("1/1000", Fraction(1, 1000)),
    ("1/100", Fraction(1, 100)),
    ("1/20", Fraction(1, 20)),
)
F0 = Fraction(0)
F1 = Fraction(1)
GRID = 10 ** 12


def parity(a, b):
    return bin(a & b).count("1") & 1


SIGN = tuple(
    tuple(-1 if parity(z, e) else 1 for e in range(8))
    for z in range(8)
)


def make_group_definitions():
    definitions = {}
    for tag in range(9):
        if tag == 0:
            member_sets = [tuple(range(8))]
        elif tag < 8:
            member_sets = [
                tuple(e for e in range(8) if parity(e, tag) == 0),
                tuple(e for e in range(8) if parity(e, tag) == 1),
            ]
        else:
            member_sets = [(e,) for e in range(8)]

        groups = []
        for members in member_sets:
            weights = tuple(
                Fraction(sum(SIGN[z][e] for e in members), 8)
                for z in range(8)
            )
            groups.append((members, weights))
        definitions[tag] = groups
    return definitions


GROUP_DEFINITIONS = make_group_definitions()


def load_records(path):
    records = {}
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            fields = line.split()
            if not fields or fields[0].startswith("#"):
                continue
            if fields[0] == "CASE" and len(fields) == 4:
                continue
            if len(fields) != 4:
                raise ValueError("bad input record")
            case, period_text, sector_text, integer_text = fields
            key = (case, int(period_text), int(sector_text))
            if key in records:
                raise ValueError("duplicate input record")
            records[key] = int(integer_text)
    if len(records) != 160:
        raise ValueError("expected exactly 160 input records")

    raw = {}
    for case in CASES:
        raw[case] = {}
        for period in (1, 2, 3, 4, 8):
            raw[case][period] = [
                records[case, period, sector] for sector in range(8)
            ]
    return raw


def polynomial_product(a, b):
    result = [F0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    result[i + j] += ai * bj
    return result


def remainder_y7(divisor):
    # divisor is monic of degree four, coefficients in ascending order.
    polynomial = [F0] * 8
    polynomial[7] = F1
    for degree in range(7, 3, -1):
        coefficient = polynomial[degree]
        if coefficient:
            shift = degree - 4
            for k in range(4):
                polynomial[shift + k] -= coefficient * divisor[k]
            polynomial[degree] = F0
    return tuple(polynomial[:4])


def dyadic_support(upper_fourth):
    if upper_fourth <= 0:
        return F0

    # Find the least integer k with (k / 2^40)^4 >= upper_fourth.
    scaled = upper_fourth * (1 << 160)
    numerator = scaled.numerator
    denominator = scaled.denominator
    floor_value = numerator // denominator
    k = isqrt(isqrt(floor_value))
    while k and (k - 1) ** 4 * denominator >= numerator:
        k -= 1
    while k ** 4 * denominator < numerator:
        k += 1
    return Fraction(k, 1 << 40)


def central_witnesses(moments, upper_fourth):
    M = dyadic_support(upper_fourth)

    if moments[0] == 0:
        return (
            (F0, F0, F0, F0),
            (F0, F0, F0, M ** 4),
        )

    m0, m1, m2, m3 = moments
    determinant = m0 * m2 - m1 * m1
    if determinant < 0:
        raise ArithmeticError("negative central variance")

    if determinant == 0:
        mean = m1 / m0
        u = 2 * mean
        v = mean * mean
    else:
        u = (m0 * m3 - m1 * m2) / determinant
        v = (m1 * m3 - m2 * m2) / determinant

    if u < 0 or v < 0 or u * u - 4 * v < 0:
        raise ArithmeticError("Gaussian nodes are not nonnegative reals")

    q = (v, -u, F1)
    lower_divisor = polynomial_product(q, q)
    lower_coefficients = remainder_y7(lower_divisor)

    denominator = M * m1 - m2
    if denominator == 0:
        c = M / 2
    else:
        c = (M * m2 - m3) / denominator
        # This fallback is inactive for consistent exact moments, but keeps
        # the Lobatto witness valid for any nonnegative central input.
        if c < 0 or c > M:
            c = M / 2

    double_node = (c * c, -2 * c, F1)
    degree_three = polynomial_product(double_node, (-M, F1))
    upper_divisor = polynomial_product((F0, F1), degree_three)
    upper_coefficients = remainder_y7(upper_divisor)
    return lower_coefficients, upper_coefficients


def feasible_triangle_vertices(ordinary_interval, cut_interval):
    ordinary_lo, ordinary_hi = ordinary_interval
    cut_lo, cut_hi = cut_interval

    candidates = [
        (ordinary_lo, cut_lo),
        (ordinary_lo, cut_hi),
        (ordinary_hi, cut_lo),
        (ordinary_hi, cut_hi),
    ]

    # Intersections of Z_z = Z_0 and Z_z = -Z_0 with vertical edges.
    for ordinary in (ordinary_lo, ordinary_hi):
        candidates.append((ordinary, ordinary))
        candidates.append((ordinary, -ordinary))

    # Intersections of those boundaries with horizontal edges.
    for cut in (cut_lo, cut_hi):
        candidates.append((cut, cut))
        candidates.append((-cut, cut))

    vertices = set()
    for ordinary, cut in candidates:
        if not (ordinary_lo <= ordinary <= ordinary_hi):
            continue
        if not (cut_lo <= cut <= cut_hi):
            continue
        if ordinary >= 0 and -ordinary <= cut <= ordinary:
            vertices.add((ordinary, cut))

    if not vertices:
        raise ArithmeticError("empty two-axis feasible domain")
    return tuple(vertices)


def lower_search(bound):
    if bound(F1) >= 0:
        return F1
    lo = F0
    hi = F1
    for _ in range(100):
        middle = (lo + hi) / 2
        if bound(middle) >= 0:
            lo = middle
        else:
            hi = middle
    return lo


def upper_search(bound):
    if bound(F0) <= 0:
        return F0
    lo = F0
    hi = F1
    for _ in range(100):
        middle = (lo + hi) / 2
        if bound(middle) <= 0:
            hi = middle
        else:
            lo = middle
    return hi


def solve_row(tag, primitive_box, group_data, central_B):
    ordinary_lo, ordinary_hi = primitive_box[3][0]
    secant_sum = ordinary_lo + ordinary_hi
    secant_product = ordinary_lo * ordinary_hi
    tangent_slope = 2 * central_B
    tangent_constant = central_B * central_B

    built_groups = []
    for weights, central_moments in group_data:
        intervals = []
        for j in range(4):
            lo = F0
            hi = F0
            for z, weight in enumerate(weights):
                primitive_lo, primitive_hi = primitive_box[j][z]
                if weight >= 0:
                    lo += weight * primitive_lo
                    hi += weight * primitive_hi
                else:
                    lo += weight * primitive_hi
                    hi += weight * primitive_lo
            if j == 0 and lo < 0:
                lo = F0
            intervals.append((lo, hi))

        upper_fourth = min(intervals[3][1], ordinary_hi)
        if upper_fourth < 0:
            raise ArithmeticError("negative fourth-moment upper envelope")
        lower_poly, upper_poly = central_witnesses(
            central_moments, upper_fourth
        )
        built_groups.append((intervals, lower_poly, upper_poly, weights))

    # Only the fourth-moment coefficients depend on the candidate purity.
    # All other independent-box contributions can be selected in advance.
    box_lower_fixed = F0
    box_upper_fixed = F0
    box_lower_terms = []
    box_upper_terms = []

    for intervals, lower_poly, upper_poly, _ in built_groups:
        for j in range(3):
            lo, hi = intervals[j]
            coefficient = lower_poly[j]
            box_lower_fixed += coefficient * (lo if coefficient >= 0 else hi)
            coefficient = upper_poly[j]
            box_upper_fixed += coefficient * (hi if coefficient >= 0 else lo)

        fourth_lo, fourth_hi = intervals[3]
        box_lower_terms.append((lower_poly[3], fourth_lo, fourth_hi))
        box_upper_terms.append((upper_poly[3], fourth_lo, fourth_hi))

    # Walsh-adjoint primitive coefficients of the two numerators.
    direct_lower_base = [[F0 for _ in range(8)] for _ in range(4)]
    direct_upper_base = [[F0 for _ in range(8)] for _ in range(4)]
    for _, lower_poly, upper_poly, weights in built_groups:
        for j in range(4):
            for z, weight in enumerate(weights):
                if weight:
                    direct_lower_base[j][z] += lower_poly[j] * weight
                    direct_upper_base[j][z] += upper_poly[j] * weight

    direct_lower_fixed = F0
    direct_upper_fixed = F0
    for j in range(4):
        for z in range(8):
            if j == 3 and z == 0:
                continue
            lo, hi = primitive_box[j][z]
            coefficient = direct_lower_base[j][z]
            direct_lower_fixed += coefficient * (lo if coefficient >= 0 else hi)
            coefficient = direct_upper_base[j][z]
            direct_upper_fixed += coefficient * (hi if coefficient >= 0 else lo)

    direct_lower_variable = direct_lower_base[3][0]
    direct_upper_variable = direct_upper_base[3][0]
    direct_B_lo, direct_B_hi = primitive_box[3][0]

    def box_lower(g):
        total = box_lower_fixed + g * secant_product
        for base, lo, hi in box_lower_terms:
            coefficient = base - g * secant_sum
            total += coefficient * (lo if coefficient >= 0 else hi)
        return total

    def box_upper(g):
        total = box_upper_fixed + g * tangent_constant
        for base, lo, hi in box_upper_terms:
            coefficient = base - g * tangent_slope
            total += coefficient * (hi if coefficient >= 0 else lo)
        return total

    def direct_lower(g):
        coefficient = direct_lower_variable - g * secant_sum
        endpoint = direct_B_lo if coefficient >= 0 else direct_B_hi
        return (
            direct_lower_fixed
            + g * secant_product
            + coefficient * endpoint
        )

    def direct_upper(g):
        coefficient = direct_upper_variable - g * tangent_slope
        endpoint = direct_B_hi if coefficient >= 0 else direct_B_lo
        return (
            direct_upper_fixed
            + g * tangent_constant
            + coefficient * endpoint
        )

    def combined_lower(g):
        first = box_lower(g)
        second = direct_lower(g)
        return first if first >= second else second

    def combined_upper(g):
        first = box_upper(g)
        second = direct_upper(g)
        return first if first <= second else second

    box_result = (
        lower_search(box_lower),
        upper_search(box_upper),
    )
    combined_result = (
        lower_search(combined_lower),
        upper_search(combined_upper),
    )

    if not (1 <= tag <= 7):
        return box_result + combined_result + combined_result

    vertices = [
        feasible_triangle_vertices(primitive_box[j][0], primitive_box[j][tag])
        for j in range(4)
    ]

    triangle_lower_fixed = F0
    triangle_upper_fixed = F0
    for j in range(3):
        ordinary_coefficient = direct_lower_base[j][0]
        cut_coefficient = direct_lower_base[j][tag]
        triangle_lower_fixed += min(
            ordinary_coefficient * ordinary + cut_coefficient * cut
            for ordinary, cut in vertices[j]
        )
        ordinary_coefficient = direct_upper_base[j][0]
        cut_coefficient = direct_upper_base[j][tag]
        triangle_upper_fixed += max(
            ordinary_coefficient * ordinary + cut_coefficient * cut
            for ordinary, cut in vertices[j]
        )

    fourth_vertices = vertices[3]
    triangle_lower_cut = direct_lower_base[3][tag]
    triangle_upper_cut = direct_upper_base[3][tag]
    triangle_lower_ordinary = direct_lower_base[3][0]
    triangle_upper_ordinary = direct_upper_base[3][0]

    def triangle_lower(g):
        ordinary_coefficient = triangle_lower_ordinary - g * secant_sum
        fourth_minimum = min(
            ordinary_coefficient * ordinary + triangle_lower_cut * cut
            for ordinary, cut in fourth_vertices
        )
        return (
            triangle_lower_fixed
            + g * secant_product
            + fourth_minimum
        )

    def triangle_upper(g):
        ordinary_coefficient = triangle_upper_ordinary - g * tangent_slope
        fourth_maximum = max(
            ordinary_coefficient * ordinary + triangle_upper_cut * cut
            for ordinary, cut in fourth_vertices
        )
        return (
            triangle_upper_fixed
            + g * tangent_constant
            + fourth_maximum
        )

    def feasible_lower(g):
        return max(box_lower(g), direct_lower(g), triangle_lower(g))

    def feasible_upper(g):
        return min(box_upper(g), direct_upper(g), triangle_upper(g))

    feasible_result = (
        lower_search(feasible_lower),
        upper_search(feasible_upper),
    )
    return box_result + combined_result + feasible_result


def grid_floor(value):
    return (value.numerator * GRID) // value.denominator


def grid_ceil(value):
    numerator = value.numerator * GRID
    denominator = value.denominator
    return -((-numerator) // denominator)


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: script.py SEALED_INPUT")
    raw = load_records(sys.argv[1])

    sector_scaled = {}
    primitive_scaled = {}
    ordinary_center = {}
    held_purity = {}

    for case in CASES:
        scale = sum(raw[case][1])
        if scale <= 0:
            raise ArithmeticError("nonpositive normalization trace")
        sector_scaled[case] = {}
        primitive_scaled[case] = {}

        for period in PERIODS:
            denominator = scale ** period
            sector_scaled[case][period] = [
                Fraction(value, denominator) for value in raw[case][period]
            ]
            primitive_scaled[case][period] = []
            for z in range(8):
                primitive = sum(
                    SIGN[z][e] * raw[case][period][e] for e in range(8)
                )
                primitive_scaled[case][period].append(
                    Fraction(primitive, denominator)
                )

        B = primitive_scaled[case][4][0]
        if B == 0:
            raise ArithmeticError("zero fourth-period denominator")
        numerator = Fraction(sum(raw[case][8]), scale ** 8)
        ordinary_center[case] = B
        held_purity[case] = numerator / (B * B)

    central_groups = {}
    for case in CASES:
        for tag in range(9):
            entries = []
            for members, weights in GROUP_DEFINITIONS[tag]:
                moments = tuple(
                    sum(
                        (sector_scaled[case][period][e] for e in members),
                        F0,
                    )
                    for period in PERIODS
                )
                entries.append((weights, moments))
            central_groups[case, tag] = entries

    for case in CASES:
        for epsilon_label, epsilon in EPSILONS:
            primitive_box = []
            one_plus_epsilon = 1 + epsilon
            for period in PERIODS:
                period_box = []
                for central in primitive_scaled[case][period]:
                    lo = central / one_plus_epsilon
                    hi = central * one_plus_epsilon
                    if lo > hi:
                        lo, hi = hi, lo
                    period_box.append((lo, hi))
                primitive_box.append(period_box)

            for tag in range(9):
                rational_endpoints = solve_row(
                    tag,
                    primitive_box,
                    central_groups[case, tag],
                    ordinary_center[case],
                )
                integer_endpoints = []
                for index, endpoint in enumerate(rational_endpoints):
                    if index & 1:
                        integer_endpoints.append(grid_ceil(endpoint))
                    else:
                        integer_endpoints.append(grid_floor(endpoint))

                target = held_purity[case]
                for pair in range(3):
                    lower = Fraction(integer_endpoints[2 * pair], GRID)
                    upper = Fraction(integer_endpoints[2 * pair + 1], GRID)
                    if lower > target or upper < target:
                        raise ArithmeticError(
                            "reported interval does not contain held purity"
                        )

                print(
                    "WALSH {} {} {} {}".format(
                        case,
                        epsilon_label,
                        tag,
                        " ".join(str(value) for value in integer_endpoints),
                    )
                )


if __name__ == "__main__":
    main()
