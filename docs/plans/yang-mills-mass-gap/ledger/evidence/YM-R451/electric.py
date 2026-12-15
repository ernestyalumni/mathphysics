#!/usr/bin/env python3
"""R451 exact all-sector squared trace and neutral electric Krylov moments."""

import sys
from dataclasses import dataclass
from time import perf_counter


LINK_COUNT = 24
VERTICES = range(8)
AXES = range(3)
PLANES = ((0, 1), (0, 2), (1, 2))
SECTORS = range(8)
ELECTRIC_DENOMINATORS = (2, 4, 15)
LAST_DEGREE = 11


def require(condition, message):
    if not condition:
        raise ValueError(message)


def link(vertex, axis):
    return 1 << (3 * vertex + axis)


def shift(vertex, axis):
    return vertex ^ (1 << axis)


def character_bits(mask, seams):
    return sum(((mask & seam).bit_count() & 1) << axis for axis, seam in enumerate(seams))


def span(generators):
    masks = [0]
    for generator in generators:
        masks += [mask ^ generator for mask in masks]
    return tuple(masks)


class BinaryBasis:
    """Original mask generators together with an exact pivot chart."""

    def __init__(self):
        self.generators = []
        self.pivots = {}

    def reduce(self, mask):
        coordinate = 0
        while mask:
            pivot = mask.bit_length() - 1
            if pivot not in self.pivots:
                break
            row, combination = self.pivots[pivot]
            mask ^= row
            coordinate ^= combination
        return mask, coordinate

    def add(self, mask):
        remainder, coordinate = self.reduce(mask)
        if remainder:
            self.pivots[remainder.bit_length() - 1] = (
                remainder, coordinate ^ (1 << len(self.generators))
            )
            self.generators.append(mask)

    def coordinate(self, mask):
        remainder, coordinate = self.reduce(mask)
        require(remainder == 0, "nonneutral mask requested in character chart")
        return coordinate


@dataclass(frozen=True)
class Geometry:
    neutral_masks: tuple
    offsets: tuple
    face_coordinates: tuple


def geometry():
    stars = [0] * len(VERTICES)
    seams = [0] * len(AXES)
    for vertex in VERTICES:
        for axis in AXES:
            bit = link(vertex, axis)
            stars[vertex] ^= bit
            stars[shift(vertex, axis)] ^= bit
            if vertex & (1 << axis):
                seams[axis] ^= bit

    def closed(mask):
        return all((mask & star).bit_count() % 2 == 0 for star in stars)

    incidence = BinaryBasis()
    for star in stars:
        incidence.add(star)
    require(len(incidence.generators) == 7, "incorrect cubic gauge-incidence rank")
    faces = []
    neutral = BinaryBasis()
    for vertex in VERTICES:
        for a, b in PLANES:
            mask = (link(vertex, a) ^ link(shift(vertex, a), b)
                    ^ link(shift(vertex, b), a) ^ link(vertex, b))
            require(mask.bit_count() == 4 and closed(mask) and character_bits(mask, seams) == 0,
                    "incorrect indexed spatial face boundary")
            faces.append(mask)
            neutral.add(mask)
    require(len(faces) == LINK_COUNT and len(neutral.generators) == 14,
            "incorrect magnetic plaquette count or neutral dimension")

    loops = [link(0, axis) ^ link(shift(0, axis), axis) for axis in AXES]
    require(all(closed(mask) and character_bits(mask, seams) == 1 << axis
                for axis, mask in enumerate(loops)), "incorrect center-sector generators")
    offsets = span(loops)
    masks = span(neutral.generators)
    require(len(offsets) * len(masks) == 1 << 17, "physical flux cosets do not exhaust the slice")
    return Geometry(masks, offsets, tuple(neutral.coordinate(face) for face in faces))


def walsh(values):
    """Unnormalized Walsh-Hadamard transform of an XOR-indexed array."""
    output = list(values)
    width = 1
    while width < len(output):
        for start in range(0, len(output), 2 * width):
            for i in range(start, start + width):
                left, right = output[i], output[i + width]
                output[i], output[i + width] = left + right, left - right
        width *= 2
    return output


def magnetic_coefficients(geom):
    coefficients = [1] + [0] * (len(geom.neutral_masks) - 1)
    for difference in geom.face_coordinates:
        coefficients = [3 * value + coefficients[i ^ difference]
                        for i, value in enumerate(coefficients)]
    require(sum(coefficients) == 4 ** LINK_COUNT and all(value > 0 for value in coefficients),
            "magnetic polynomial lost a face or a neutral coefficient")
    return coefficients


def electric_sectors(geom, q):
    by_degree = [q ** (LINK_COUNT - degree) for degree in range(LINK_COUNT + 1)]
    return [
        [by_degree[(mask ^ offset).bit_count()] for mask in geom.neutral_masks]
        for offset in geom.offsets
    ]


def trace_squared(sectors, magnetic_square_hat):
    total = 0
    for sector, electric in zip(SECTORS, sectors):
        electric_hat = walsh(electric)
        numerator = sum(h * d * d for h, d in zip(magnetic_square_hat, electric_hat))
        value, remainder = divmod(numerator, len(electric))
        require(remainder == 0 and value > 0, f"invalid squared trace in sector {sector}")
        total += value
    return total


def apply_magnetic_electric(electric, magnetic_hat, vector):
    # MD acts on a column by electric multiplication before magnetic convolution.
    electrical = [weight * value for weight, value in zip(electric, vector)]
    electrical_hat = walsh(electrical)
    scaled = walsh(m * v for m, v in zip(magnetic_hat, electrical_hat))
    n = len(electric)
    require(all(value >= 0 and value % n == 0 for value in scaled),
            "neutral Krylov vector is not an exact nonnegative integer vector")
    return [value // n for value in scaled]


def neutral_moments(electric, magnetic, magnetic_hat, scale):
    vector = [1] + [0] * (len(electric) - 1)
    moments = [1]
    power_scale = 1
    for degree in range(1, LAST_DEGREE + 1):
        vector = apply_magnetic_electric(electric, magnetic_hat, vector)
        power_scale *= scale
        require(0 < vector[0] <= power_scale, f"invalid neutral moment at degree {degree}")
        moments.append(vector[0])
        if degree == 1:
            require(all(value == electric[0] * coefficient
                        for value, coefficient in zip(vector, magnetic)),
                    "first Krylov vector does not place the electric factor before the magnetic one")
        if degree == 2:
            direct = electric[0] * sum(d * m * m for d, m in zip(electric, magnetic))
            require(moments[2] == direct, "second neutral moment disagrees with direct contraction")
    for degree in range(1, LAST_DEGREE):
        require(moments[degree] ** 2 <= moments[degree - 1] * moments[degree + 1],
                f"neutral moment log-convexity failed at degree {degree}")
    return moments


def main():
    if len(sys.argv) != 1:
        raise SystemExit("usage: python3 electric.py")
    geom = geometry()
    magnetic = magnetic_coefficients(geom)
    magnetic_hat = walsh(magnetic)
    magnetic_square_hat = walsh(coefficient * coefficient for coefficient in magnetic)

    for q in ELECTRIC_DENOMINATORS:
        started = perf_counter()
        electric = electric_sectors(geom, q)
        scale = q ** LINK_COUNT * 4 ** LINK_COUNT
        second = trace_squared(electric, magnetic_square_hat)
        moments = neutral_moments(electric[0], magnetic, magnetic_hat, scale)
        require(moments[2] <= second <= (1 << 17) * scale ** 2,
                f"all-sector squared trace outside its bounds at q={q}")
        print("trace2", q, second)
        for degree, value in enumerate(moments):
            print("vector", q, degree, value)
        print("time", q, f"{perf_counter() - started:.6f}", file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
