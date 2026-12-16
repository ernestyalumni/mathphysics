"""Exact Wilson bridges by summing temporal gauges and fixing path states."""

import argparse
from fractions import Fraction
from itertools import product

EDGES = ((0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5))
STATES = range(4)


def temporal_masks():
    """Fix temporal gauge bit 0; the other 32 choices give the cuts."""
    for gauge in range(0, 64, 2):
        yield sum(
            ((((gauge >> left) ^ (gauge >> right)) & 1) << edge)
            for edge, (left, right) in enumerate(EDGES)
        )


def slab(links, spatial):
    sums = []
    for delta in STATES:
        total = 0
        for cut in temporal_masks():
            face_mask = delta ^ cut
            weight = 1
            for edge, strength in enumerate(links):
                if not (face_mask & (1 << edge)):
                    weight *= strength
            total += weight
        sums.append(total)
    return [
        [
            sums[x ^ y]
            * (spatial[0] if y & 1 == 0 else 1)
            * (spatial[1] if y & 2 == 0 else 1)
            for y in STATES
        ]
        for x in STATES
    ]


def fixture(name):
    if name in ("A", "C"):
        count, center = 16, 8
        minimum = 2 if name == "C" else 1
        temporal = [
            (1024,) * len(EDGES)
            if t in (12, 13)
            else tuple(minimum + (t + edge) % 2 for edge in range(len(EDGES)))
            for t in range(count)
        ]
        spatial = [
            (1, 1) if 12 <= j <= 14 else (1 + j % 2, 1 + (j + 1) % 3)
            for j in range(count)
        ]
        spatial.append(spatial[0])
        windows = ((1, 3), (4, 6), (9, 11), (12, 14))
    elif name == "B":
        count, center = 10, 5
        temporal = [(2 if t < center else 1024,) * len(EDGES) for t in range(count)]
        spatial = [(1, 1)] * (count + 1)
        windows = ((1, 3),)
    else:
        raise ValueError(f"invalid fixture {name}")
    return temporal, spatial, center, windows


def mass(kernels, restrictions):
    """Sum the constrained open path without constructing interval matrices."""
    start = restrictions.get(0)
    distribution = [int(start is None or x == start) for x in STATES]
    for index, matrix in enumerate(kernels, 1):
        fixed = restrictions.get(index)
        distribution = [
            sum(distribution[x] * matrix[x][y] for x in STATES)
            if fixed is None or y == fixed
            else 0
            for y in STATES
        ]
    return sum(distribution)


def emit(tag, name, keys, weight, normalizer):
    probability = Fraction(weight, normalizer)
    print(tag, name, *keys, probability.numerator, probability.denominator)


def bridge(tag, name, prefix, kernels, center):
    end = len(kernels)
    for x, y in product(STATES, repeat=2):
        normalizer = mass(kernels, {0: x, end: y})
        for z in STATES:
            weight = mass(kernels, {0: x, center: z, end: y})
            emit(tag, name, (*prefix, x, y, z), weight, normalizer)


def complete(name, variant, kernels, count, center):
    end = len(kernels)
    normalizer = sum(mass(kernels, {0: x, end: x}) for x in STATES)
    for x, y in product(STATES, repeat=2):
        restrictions = {0: x, count: y, end: x}
        endpoint_mass = mass(kernels, restrictions)
        for z in STATES:
            weight = mass(kernels, {**restrictions, center: z})
            emit("COMPLETE", name, (variant, x, y, z), weight, endpoint_mass)
    for x, y in product(STATES, repeat=2):
        endpoint_mass = mass(kernels, {0: x, count: y, end: x})
        emit("ENDPOINT", name, (variant, x, y), endpoint_mass, normalizer)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--stretch", action="store_true")
    selection = "C" if parser.parse_args().stretch else "AB"
    for name in selection:
        temporal, spatial, center, windows = fixture(name)
        count = len(temporal)
        kernels = [slab(links, spatial[t + 1]) for t, links in enumerate(temporal)]
        for index, matrix in enumerate(kernels):
            for x, y in product(STATES, repeat=2):
                print("KERNEL", name, index, x, y, matrix[x][y])
        bridge("BRIDGE", name, (), kernels, center)
        for left, right in windows:
            bridge("WINDOW", name, (left, right), kernels[left:right], 1)

        reflected = [slab(temporal[t], spatial[t]) for t in range(count - 1, -1, -1)]
        stiff = [
            slab((1024,) * len(EDGES), (3, 2)),
            slab((2,) * len(EDGES), spatial[0]),
        ]
        complete(name, "reflection", kernels + reflected, count, center)
        complete(name, "stiff", kernels + stiff, count, center)

        for x, z in product(STATES, repeat=2):
            weight = mass(kernels, {0: x, center: z})
            emit("OPEN", name, (x, z), weight, mass(kernels, {0: x}))
        normalizer = sum(mass(kernels, {0: x, count: x}) for x in STATES)
        for x, z in product(STATES, repeat=2):
            emit(
                "CYCLE", name, (x, z),
                mass(kernels, {0: x, center: z, count: x}),
                normalizer,
            )


if __name__ == "__main__":
    main()
