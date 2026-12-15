#!/usr/bin/env python3
"""Direct gauge-orbit producer for the frozen YM-R432 schema."""

import json
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product


SITES = (0, 1)
X, Y, Z = AXES = (0, 1, 2)
LINK_COUNT = len(SITES) * len(AXES)
KERNEL_SCALE_BITS = 2 * LINK_COUNT
TRANSFER_SCALE_BITS = 16
TRANSFER_SCALE = 1 << TRANSFER_SCALE_BITS
TRACE_POWERS = (1, 2, 6)
SECTORS = tuple(product((0, 1), repeat=3))


def shift(site, axis):
    return 1 - site if axis == Z else site


def bond(site, axis):
    return 1 << (len(AXES) * site + axis)


def paired_bonds(axis):
    return bond(0, axis) ^ bond(1, axis)


def plaquette_masks():
    return [
        bond(site, axis)
        ^ bond(shift(site, axis), other)
        ^ bond(shift(site, other), axis)
        ^ bond(site, other)
        for site in SITES
        for axis, other in combinations(AXES, 2)
    ]


def gauge_flip(vertex):
    mask = 0
    for site in SITES:
        for axis in AXES:
            if (site == vertex) != (shift(site, axis) == vertex):
                mask ^= bond(site, axis)
    return mask


def canonical(config):
    if config & bond(0, Z):
        return config ^ GAUGE_FLIP
    return config


def character(config, mask):
    return 1 if (config & mask).bit_count() % 2 == 0 else -1


GAUGE_FLIP = gauge_flip(1)
CENTERS = (paired_bonds(X), paired_bonds(Y), bond(1, Z))


def center_mask(bits):
    mask = 0
    for bit, center in zip(bits, CENTERS):
        if bit:
            mask ^= center
    return mask


def integer_transfer(configs):
    """Return J = 2^16 hKh, summing temporal weights over the gauge images."""
    faces = plaquette_masks()
    expected = Counter({0: 2, paired_bonds(X): 2, paired_bonds(Y): 2})
    if Counter(faces) != expected or GAUGE_FLIP != paired_bonds(Z):
        raise ValueError("incorrect plaquette or gauge multiplicity")

    # A negative face contributes 1/2 to h^2. Each nonconstant mask is repeated.
    half_counts = [sum(character(config, face) == -1 for face in faces) // 2
                   for config in configs]
    weights = [3 ** (LINK_COUNT - flips) for flips in range(LINK_COUNT + 1)]
    matrix = []
    for source, left_count in zip(configs, half_counts):
        row = []
        for target, right_count in zip(configs, half_counts):
            mismatch = source ^ target
            image_sum = (
                weights[mismatch.bit_count()]
                + weights[(mismatch ^ GAUGE_FLIP).bit_count()]
            )
            remaining_bits = (
                TRANSFER_SCALE_BITS - KERNEL_SCALE_BITS - left_count - right_count
            )
            row.append(image_sum << remaining_bits)
        matrix.append(row)
    return matrix


def diagonal(values):
    return [[value if i == j else 0 for j in range(len(values))]
            for i, value in enumerate(values)]


def multiply(left, right):
    columns = tuple(zip(*right))
    return [[sum(a * b for a, b in zip(row, column)) for column in columns]
            for row in left]


def powers_through_six(transfer):
    result = [diagonal([1] * len(transfer))]
    for _ in range(max(TRACE_POWERS)):
        result.append(multiply(result[-1], transfer))
    return result


def trace(matrix):
    return sum(row[i] for i, row in enumerate(matrix))


def trace_product(left, right):
    return sum(a * b for row, column in zip(left, zip(*right))
               for a, b in zip(row, column))


def emit(row):
    print(json.dumps(row, ensure_ascii=True))


def emit_sectors(powers, permutations):
    """Use the character sum of center permutations in the orbit basis."""
    for sector in SECTORS:
        signs = {
            action: (-1) ** sum(a * b for a, b in zip(sector, action))
            for action in SECTORS
        }
        for power in (0, *TRACE_POWERS):
            matrix = powers[power]
            projected = sum(
                signs[action] * sum(matrix[target][source]
                                    for source, target in enumerate(permutations[action]))
                for action in SECTORS
            )
            if projected % len(SECTORS) != 0:
                raise ArithmeticError("noninteger trace of the scaled sector operator")
            sector_trace = projected // len(SECTORS)
            if power == 0:
                if sector_trace != 4:
                    raise ArithmeticError("wrong orbit-space center multiplicity")
                emit(["dimension", *sector, sector_trace])
            else:
                absolute = Fraction(sector_trace, TRANSFER_SCALE ** power)
                emit(["sector", *sector, power, str(absolute)])


def emit_raw(configs, powers, z_permutation):
    ex = [character(config, paired_bonds(X)) for config in configs]
    winding = [character(config, paired_bonds(Z)) for config in configs]
    mixed = diagonal([4 * a + b for a, b in zip(ex, winding)])

    # 2 P_{z,+} W_z P_{z,-} = W_z (I - C_z), where C_z flips the z seam.
    reverse = diagonal(winding)
    for row, image in enumerate(z_permutation):
        reverse[row][image] -= winding[row]
    reverse_adjoint = list(zip(*reverse))
    insertions = (
        ("ex", diagonal(ex), 1),
        ("z", diagonal(winding), 1),
        ("mixed", mixed, 4),
        ("reverse", reverse, 2),
        ("reverse_adjoint", reverse_adjoint, 2),
    )

    denominator = trace(powers[6])
    for label, insertion, scale in insertions:
        adjoint = list(zip(*insertion))
        for delay in (1, 2, 3):
            left = multiply(powers[6 - delay], adjoint)
            right = multiply(powers[delay], insertion)
            value = Fraction(trace_product(left, right), denominator * scale ** 2)
            emit(["raw", label, delay, str(value)])


@dataclass(frozen=True)
class Sqrt41:
    rational: Fraction = Fraction(0)
    radical: Fraction = Fraction(0)

    def __add__(self, other):
        return Sqrt41(self.rational + other.rational, self.radical + other.radical)

    def __mul__(self, other):
        return Sqrt41(
            self.rational * other.rational + 41 * self.radical * other.radical,
            self.rational * other.radical + self.radical * other.rational,
        )

    def scale(self, factor):
        return Sqrt41(self.rational * factor, self.radical * factor)

    def reciprocal(self):
        norm = self.rational ** 2 - 41 * self.radical ** 2
        return Sqrt41(self.rational / norm, -self.radical / norm)

    def encoded(self):
        return [str(self.rational), str(self.radical)]


ZERO = Sqrt41()
ONE = Sqrt41(Fraction(1))
FIVE = Sqrt41(Fraction(5))
RADICAL_MINUS_FOUR = Sqrt41(Fraction(-4), Fraction(1))


def trial_columns(configs):
    """Evaluate the prescribed electric eigenvectors as orbit functions."""
    va = []
    vd = []
    for config in configs:
        x_pair = character(config, paired_bonds(X))
        y_pair = character(config, paired_bonds(Y))
        x_minus = RADICAL_MINUS_FOUR.scale(-1) + FIVE.scale(x_pair)
        y_plus = FIVE + RADICAL_MINUS_FOUR.scale(y_pair)
        y_minus = RADICAL_MINUS_FOUR.scale(-1) + FIVE.scale(y_pair)
        va.append(x_minus * y_plus)
        vd.append(x_minus * y_minus)
    mixed = [a + d for a, d in zip(va, vd)]
    return (("mixed", (mixed,)), ("both", (va, vd)), ("d_only", (vd,)))


def apply_integer_matrix(matrix, column):
    return [sum((entry.scale(weight) for weight, entry in zip(row, column)), ZERO)
            for row in matrix]


def emit_moments(configs, powers):
    lambda_plus = Sqrt41(Fraction(25, 64), Fraction(3, 64))
    vacuum = lambda_plus * lambda_plus
    step = vacuum.reciprocal().scale(Fraction(1, TRANSFER_SCALE))
    factors = [ONE]
    for _ in range(3):
        factors.append(factors[-1] * step)

    # Orbit functions use probability Haar, so their inner product is the average.
    orbit_weight = Fraction(1, len(configs))
    for label, columns in trial_columns(configs):
        for power, factor in enumerate(factors):
            transferred = [apply_integer_matrix(powers[power], column)
                           for column in columns]
            for i, left in enumerate(columns):
                for k, right in enumerate(transferred):
                    overlap = sum((a * b for a, b in zip(left, right)), ZERO)
                    value = overlap.scale(orbit_weight) * factor
                    emit(["moment", label, power, i, k, value.encoded()])


def main():
    configs = sorted({canonical(config) for config in range(1 << LINK_COUNT)})
    indices = {config: i for i, config in enumerate(configs)}
    permutations = {}
    for action in SECTORS:
        mask = center_mask(action)
        permutations[action] = [indices[canonical(config ^ mask)] for config in configs]

    powers = powers_through_six(integer_transfer(configs))
    emit_sectors(powers, permutations)
    for power in TRACE_POWERS:
        value = Fraction(trace(powers[power]), TRANSFER_SCALE ** power)
        emit(["full", power, str(value)])
    emit_raw(configs, powers, permutations[0, 0, 1])
    emit_moments(configs, powers)


if __name__ == "__main__":
    main()
