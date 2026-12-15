#!/usr/bin/env python3
"""Exact even-flow transfer rows for the prescribed YM-R447 twisted boxes."""

import argparse
import sys
from dataclasses import dataclass
from itertools import product
from math import prod
from time import perf_counter


CASES = (("A", 16, 1), ("B", 3, 1), ("Z", 2, 0))
SHAPES = ((1, 1, 1, 1), (1, 1, 1, 2), (1, 1, 2, 2), (1, 2, 2, 2), (2, 2, 2, 2))
SPATIAL_PLANES = ((0, 1), (0, 2), (1, 2))
AXES = range(3)
SECTORS = range(8)
TARGET_SHAPE = (1, 1, 2, 2)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def functional(mask, cuts):
    return sum(((mask & cut).bit_count() & 1) << axis for axis, cut in enumerate(cuts))


def span(basis):
    members = [0]
    for vector in basis:
        members += [member ^ vector for member in members]
    return tuple(members)


class BinaryBasis:
    """Keep original generators and their exact binary coordinate reductions."""

    def __init__(self):
        self.generators = []
        self.pivots = {}

    def reduce(self, mask):
        coordinate = 0
        while mask:
            pivot = mask.bit_length() - 1
            if pivot not in self.pivots:
                break
            vector, vector_coordinate = self.pivots[pivot]
            mask ^= vector
            coordinate ^= vector_coordinate
        return mask, coordinate

    def add(self, mask):
        residue, coordinate = self.reduce(mask)
        if residue:
            pivot = residue.bit_length() - 1
            self.pivots[pivot] = residue, coordinate ^ (1 << len(self.generators))
            self.generators.append(mask)

    def coordinate(self, mask):
        residue, coordinate = self.reduce(mask)
        require(residue == 0, "spatial face outside the neutral character group")
        return coordinate


@dataclass(frozen=True)
class Spatial:
    link_count: int
    neutral_masks: tuple
    offsets: tuple
    faces: tuple


def build_spatial(lengths):
    vertices = tuple(tuple(reversed(site))
                     for site in product(*(range(length) for length in reversed(lengths))))
    sites = {point: i for i, point in enumerate(vertices)}

    def neighbor(vertex, axis):
        point = list(vertices[vertex])
        point[axis] = (point[axis] + 1) % lengths[axis]
        return sites[tuple(point)]

    def link(vertex, axis):
        return 1 << (3 * vertex + axis)

    stars = [0] * len(vertices)
    seams = [0] * 3
    for vertex, point in enumerate(vertices):
        for axis in AXES:
            bit = link(vertex, axis)
            stars[vertex] ^= bit
            stars[neighbor(vertex, axis)] ^= bit
            if point[axis] == lengths[axis] - 1:
                seams[axis] ^= bit

    def closed(mask):
        return all((mask & star).bit_count() % 2 == 0 for star in stars)

    gauge = BinaryBasis()
    for star in stars:
        gauge.add(star)
    require(len(gauge.generators) == len(vertices) - 1, "unexpected gauge-incidence rank")

    raw_faces = []
    neutral = BinaryBasis()
    for vertex, point in enumerate(vertices):
        for plane, (a, b) in enumerate(SPATIAL_PLANES):
            boundary = (link(vertex, a) ^ link(neighbor(vertex, a), b)
                        ^ link(neighbor(vertex, b), a) ^ link(vertex, b))
            stacked = point[a] == lengths[a] - 1 and point[b] == lengths[b] - 1
            stack_bit = (1 << plane) if stacked else 0
            raw_faces.append((boundary, stack_bit))
            require(closed(boundary) and functional(boundary, seams) == 0,
                    "a plaquette boundary is not a neutral closed flow")
            neutral.add(boundary)

    require(len(raw_faces) == 3 * len(vertices), "lost an indexed spatial face")
    for plane, (a, b) in enumerate(SPATIAL_PLANES):
        expected = len(vertices) // (lengths[a] * lengths[b])
        require(sum(stack == 1 << plane for _, stack in raw_faces) == expected,
                "wrong spatial pair seam cardinality")
    require(len(neutral.generators) == 2 * len(vertices) - 2,
            "incorrect neutral-flow dimension")

    windings = []
    for axis in AXES:
        vertex, cycle = 0, 0
        for _ in range(lengths[axis]):
            cycle ^= link(vertex, axis)
            vertex = neighbor(vertex, axis)
        require(vertex == 0 and closed(cycle) and functional(cycle, seams) == 1 << axis
                and cycle.bit_count() == lengths[axis], "incorrect winding representative")
        windings.append(cycle)
    offsets = span(windings)
    require(tuple(functional(mask, seams) for mask in offsets) == tuple(SECTORS),
            "center offsets have the wrong sector labels")

    # Keep all indexed faces, even if a length-one coordinate makes the mask zero.
    faces = tuple((neutral.coordinate(mask), stack) for mask, stack in raw_faces)
    neutral_masks = span(neutral.generators)
    require(len(neutral_masks) * len(offsets) == 1 << (2 * len(vertices) + 1),
            "closed flows are not exhausted by their center sectors")
    return Spatial(3 * len(vertices), neutral_masks, offsets, faces)


def walsh(values):
    """Unnormalized Walsh-Hadamard transform, in the same chart as XOR addition."""
    transformed = list(values)
    step = 1
    while step < len(transformed):
        for start in range(0, len(transformed), 2 * step):
            for i in range(start, start + step):
                a, b = transformed[i], transformed[i + step]
                transformed[i], transformed[i + step] = a + b, a - b
        step *= 2
    return transformed


def electric_weights(spatial, c0, c1):
    by_degree = [c0 ** (spatial.link_count - degree) * c1 ** degree
                 for degree in range(spatial.link_count + 1)]
    return [
        [by_degree[(offset ^ mask).bit_count()] for mask in spatial.neutral_masks]
        for offset in spatial.offsets
    ]


def xor_autocorrelation(weights):
    squared_hat = [value * value for value in walsh(weights)]
    scaled = walsh(squared_hat)
    n = len(weights)
    require(all(value >= 0 and value % n == 0 for value in scaled),
            "electric inverse Walsh autocorrelation is not nonnegative integral")
    result = [value // n for value in scaled]
    require(result[0] == sum(value * value for value in weights),
            "zero-difference electric autocorrelation disagrees with the direct square")
    return result


def magnetic_coefficients(spatial, magnetic_mask, c0, c1):
    size = len(spatial.neutral_masks)
    coefficients = [1] + [0] * (size - 1)
    scalar_check = 1
    for difference, stack_bit in spatial.faces:
        signed = -c1 if magnetic_mask & stack_bit else c1
        coefficients = [c0 * value + signed * coefficients[coordinate ^ difference]
                        for coordinate, value in enumerate(coefficients)]
        scalar_check *= c0 + signed
    require(sum(coefficients) == scalar_check, "spatial character product lost an indexed face")
    return coefficients


def partitions(shape, spatial, c0, c1):
    weights = electric_weights(spatial, c0, c1)
    if shape[0] == 1:
        electric = [sum(row) for row in weights]
    else:
        electric = [xor_autocorrelation(row) for row in weights]

    rows = []
    for magnetic_mask in SECTORS:
        coefficients = magnetic_coefficients(spatial, magnetic_mask, c0, c1)
        if shape[0] == 1:
            sectors = [coefficients[0] * total for total in electric]
        else:
            squares = [value * value for value in coefficients]
            sectors = [sum(a * b for a, b in zip(squares, row)) for row in electric]
        require(all(value >= 0 for value in sectors), "negative unprojected center sector trace")
        # The low three mask bits are temporal planes 01, 02, 03. Their
        # insertion acts by a character of the three center charges.
        rows.extend(walsh(sectors))
    require(len(rows) == 64 and all(value > 0 for value in rows),
            "twisted partition is missing or not strictly positive")
    return rows


def verify_controls(shape, case, c0, c1, values):
    if shape == SHAPES[0]:
        expected = [
            prod(c0 + (-c1 if mask & (1 << plane) else c1) for plane in range(6))
            for mask in range(64)
        ]
        require(values == expected, "one-site box lost a collapsed plaquette or twist")
    if case == "Z":
        require(all(value == 2 ** (6 * prod(shape)) for value in values),
                "constant plaquette weights depend on the twist")
    if shape == TARGET_SHAPE and case != "Z":
        require(values[1] < values[1 << 5],
                "the inequivalent single 01 and 23 twists are not distinguished")


def swap_twist_bits(mask):
    different = (mask & 1) ^ ((mask >> 5) & 1)
    return mask ^ (different * ((1 << 5) | 1))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("pilot", "full"))
    parser.add_argument("--mutant", choices=("swap-01-23",))
    args = parser.parse_args()
    if args.mutant and args.mode != "full":
        parser.error("the swapped-plane control needs the full mode to include its target shape")

    shapes = (SHAPES[0], SHAPES[-1]) if args.mode == "pilot" else SHAPES
    geometries = {lengths: build_spatial(lengths) for lengths in dict.fromkeys(s[1:] for s in shapes)}
    for case, c0, c1 in CASES:
        for shape in shapes:
            started = perf_counter()
            values = partitions(shape, geometries[shape[1:]], c0, c1)
            verify_controls(shape, case, c0, c1, values)
            mutate = args.mutant and shape == TARGET_SHAPE
            for mask in range(64):
                source_mask = swap_twist_bits(mask) if mutate else mask
                print(case, *shape, mask, values[source_mask])
            print("time", case, *shape, f"{perf_counter() - started:.6f}",
                  file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
