#!/usr/bin/env python3
"""Exact indexed planar coefficient DP for the registered R456 cases."""

import argparse
from dataclasses import dataclass
from fractions import Fraction
from itertools import permutations, product
from math import factorial, lcm, prod
import sys


WILSON = (("r18", 1, 8), ("r12", 1, 2), ("r34", 3, 4))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def set_bits(word):
    while word:
        bit = word & -word
        yield bit.bit_length() - 1
        word ^= bit


@dataclass(frozen=True)
class Plane:
    area: int
    boundary: tuple
    by_rank: tuple


def indexed_plane(length):
    area = length**2
    full = (1 << area) - 1

    def site(x, y):
        return (x % length) * length + (y % length)

    def edge(x, y, axis):
        return 2 * site(x, y) + axis

    faces = []
    incident_faces = []
    rotated_bits = []
    for x, y in product(range(length), repeat=2):
        # Positive bonds are indexed by their own start site and direction,
        # including the pair of distinct bonds between two sites at L=2.
        bonds = (edge(x, y, 0), edge(x + 1, y, 1), edge(x, y + 1, 0), edge(x, y, 1))
        require(len(set(bonds)) == 4, f"L={length}: face lost an indexed bond")
        faces.append(sum(1 << bond for bond in bonds))
        # The opposing face starts are derived from the bond direction,
        # independently of the four-bond list for each face.
        here = 1 << site(x, y)
        incident_faces.append(here | (1 << site(x, y - 1)))
        incident_faces.append(here | (1 << site(x - 1, y)))
        rotated_bits.append(1 << site(-y - 1, x))

    require(len(faces) == area and len(set(faces)) == area and
            len(incident_faces) == 2 * area and all(pair.bit_count() == 2 for pair in incident_faces),
            f"L={length}: indexed torus incidence counts failed")

    xor_masks = [0] * (full + 1)
    rotated = [0] * (full + 1)
    boundary = [0] * (full + 1)
    by_rank = [[] for _ in range(area + 1)]
    by_rank[0].append(0)
    for selected in range(1, full + 1):
        first = selected & -selected
        face = first.bit_length() - 1
        remaining = selected ^ first
        direct = xor_masks[remaining] ^ faces[face]
        xor_masks[selected] = direct
        rotated[selected] = rotated[remaining] | rotated_bits[face]

        counted = 0
        for bond, pair in enumerate(incident_faces):
            attached = selected & pair
            if attached and attached != pair:
                counted |= 1 << bond
        require(direct == counted,
                f"L={length}, subset={selected}: direct and bond-counted boundaries differ")
        rank = selected.bit_count()
        perimeter = direct.bit_count()
        require((perimeter > 0) == (selected != full) and perimeter % 2 == 0
                and perimeter <= 4 * min(rank, area - rank),
                f"L={length}, subset={selected}: invalid boundary perimeter")
        boundary[selected] = perimeter
        by_rank[rank].append(selected)

    require(all(boundary[s] == boundary[s ^ full] == boundary[rotated[s]]
                for s in range(full + 1)),
            f"L={length}: rotation or complementary boundary control failed")
    return Plane(area, tuple(boundary), tuple(tuple(masks) for masks in by_rank))


def integer_weights(plane, weight):
    perimeters = sorted(set(plane.boundary) - {0})
    factors = {perimeter: weight(perimeter) for perimeter in perimeters}
    common = lcm(*(value.denominator for value in factors.values()))
    integer = {perimeter: ratio.numerator * (common // ratio.denominator)
               for perimeter, ratio in factors.items()}
    return common, integer


def rotor_coefficient(plane):
    common, weights = integer_weights(plane, lambda boundary: Fraction(2, 3 * boundary))
    full = (1 << plane.area) - 1
    numerator = [1] + [0] * (full - 1)
    for selected in range(1, full):
        earlier = sum(numerator[selected ^ (1 << face)] for face in set_bits(selected))
        numerator[selected] = weights[plane.boundary[selected]] * earlier
    total = sum(numerator[full ^ (1 << face)] for face in range(plane.area))
    return Fraction(total, 4**plane.area * common**(plane.area - 1))


def subset_zeta(values):
    stride = 1
    while stride < len(values):
        for base in range(0, len(values), 2 * stride):
            for mask in range(base, base + stride):
                lower = values[mask]
                if lower:
                    values[mask + stride] += lower
        stride *= 2


def wilson_coefficient(plane, p, q):
    common, weights = integer_weights(
        plane, lambda boundary: Fraction(p**boundary, q**boundary - p**boundary)
    )
    size = 1 << plane.area
    # Before rank k, running[S] is B^(k-1) times the sum of f(T)
    # over T contained in S with rank below k. The empty term is one.
    running = [1] * size
    for rank in range(1, plane.area):
        zeta = [0] * size
        for selected in plane.by_rank[rank]:
            zeta[selected] = weights[plane.boundary[selected]] * running[selected]
            running[selected] = 0
        subset_zeta(zeta)
        # The transformed rank-k term uses denominator B^k. Rescale
        # the earlier ranks by one B and keep only the still-needed masks.
        for future_masks in plane.by_rank[rank + 1:]:
            for selected in future_masks:
                running[selected] = common * running[selected] + zeta[selected]
    # The full set contributes no final inverse.
    return Fraction(running[-1], 4**plane.area * common**(plane.area - 1))


def rotor_even_lower(area):
    half = area // 2
    return Fraction(factorial(area),
                    4**area * 6**(area - 1) * factorial(half) * factorial(half - 1))


def small_perimeter(selected):
    """Closed L=2 perimeter table from the pair types, separate from indexed XOR."""
    count = len(selected)
    require(1 <= count <= 3, "small perimeter only covers proper nonempty subsets")
    if count == 2 and selected[0] ^ selected[1] == 3:
        return 8
    return 4


def small_rotor_control():
    total = Fraction(0)
    orders = 0
    for order in permutations(range(4)):
        total += Fraction(1, prod(3 * small_perimeter(order[:j]) for j in (1, 2, 3))) * 2**3
        orders += 1
    result = total / 4**4
    require(orders == 24 and result == Fraction(5, 13824), "explicit L=2 rotor fixture failed")
    return result


def small_wilson_control(p, q):
    def inverse(boundary):
        return Fraction(p**boundary, q**boundary - p**boundary)

    total = Fraction(0)
    counts = []
    for parts in range(1, 5):
        count = 0
        for assignment in product(range(parts), repeat=4):
            if len(set(assignment)) != parts:
                continue
            prefix = []
            term = Fraction(1)
            for part in range(parts - 1):
                prefix.extend(i for i, group in enumerate(assignment) if group == part)
                term *= inverse(small_perimeter(prefix))
            total += term
            count += 1
        counts.append(count)

    t, u = inverse(4), inverse(8)
    explicit = 1 + 12 * t + 2 * u + 28 * t**2 + 8 * t * u + 16 * t**3 + 8 * t**2 * u
    require(counts == [1, 14, 36, 24] and total == explicit,
            "explicit L=2 ordered-partition fixture failed")
    return total / 4**4


def values_for_length(length):
    plane = indexed_plane(length)
    rotor = rotor_coefficient(plane)
    wilson = tuple(wilson_coefficient(plane, p, q) for _, p, q in WILSON)
    require(rotor > 0 and 0 < wilson[0] < wilson[1] < wilson[2],
            f"L={length}: positivity or strict Wilson monotonicity failed")
    if plane.area % 2 == 0:
        require(rotor >= rotor_even_lower(plane.area),
                f"L={length}: even-area rotor factorial lower bound failed")
    if length == 2:
        require(rotor == small_rotor_control(), "L=2 rotor recursion disagrees with explicit orders")
        require(wilson == tuple(small_wilson_control(p, q) for _, p, q in WILSON),
                "L=2 Wilson recursion disagrees with explicit ordered partitions")
    return (("rotor", rotor),) + tuple((name, value) for (name, _, _), value in zip(WILSON, wilson))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true", help="emit only the four registered L=2 rows")
    args = parser.parse_args()
    lengths = (2,) if args.pilot else (2, 3, 4)
    for length in lengths:
        for name, value in values_for_length(length):
            print(name, length, value.numerator, value.denominator)


if __name__ == "__main__":
    try:
        main()
    except ValueError as error:
        print(f"error: {error}", file=sys.stderr)
        raise SystemExit(2) from error
