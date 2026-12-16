"""Count face parity classes, then compose integer Wilson slab matrices."""

import argparse
from fractions import Fraction
from itertools import product

NSTATE = 4
STATES = range(NSTATE)
CYCLES = ((0, 2, 4, 5), (1, 3, 5, 6))
EDGE_MARKS = tuple(
    int(edge in CYCLES[0]) + 2 * int(edge in CYCLES[1]) for edge in range(7)
)


def transfer(ratios, destination):
    parity_weight = [1, 0, 0, 0]
    for ratio, mark in zip(ratios, EDGE_MARKS, strict=True):
        parity_weight = [
            ratio * parity_weight[parity] + parity_weight[parity ^ mark]
            for parity in STATES
        ]
    face_weight = [
        destination[0] ** (1 - (p & 1)) * destination[1] ** (1 - (p >> 1))
        for p in STATES
    ]
    return tuple(
        tuple(parity_weight[x ^ y] * face_weight[y] for y in STATES)
        for x in STATES
    )


def slab_weights(name):
    if name in ("A", "C"):
        size, midpoint = 16, 8
        offset = 1 + (name == "C")
        template = [
            tuple(1024 if t in range(12, 14) else offset + (t + e) % 2 for e in range(7))
            for t in range(size)
        ]
        onsite = [
            (1, 1) if j in (12, 13, 14) else (1 + j % 2, 1 + (j + 1) % 3)
            for j in range(size)
        ]
        windows = [(1, 3), (4, 6), (9, 11), (12, 14)]
    elif name == "B":
        size, midpoint = 10, 5
        template = [(2,) * 7] * midpoint + [(1024,) * 7] * (size - midpoint)
        onsite = [(1, 1)] * size
        windows = [(1, 3)]
    else:
        raise ValueError(f"unknown fixture {name}")
    return template, onsite + [onsite[0]], midpoint, windows


def multiply(left, right):
    return tuple(
        tuple(sum(left[i][k] * right[k][j] for k in STATES) for j in STATES)
        for i in STATES
    )


def interval(mats):
    result = tuple(tuple(int(i == j) for j in STATES) for i in STATES)
    for step in mats:
        result = multiply(result, step)
    return result


def emit(tag, name, labels, numerator, denominator):
    value = Fraction(numerator, denominator)
    print(tag, name, *labels, value.numerator, value.denominator)


def bridge(name, scope, left, right, complement=None):
    whole = multiply(left, right)
    if complement is None:
        tag = "WINDOW" if scope else "BRIDGE"
    else:
        tag = "COMPLETE"
    for x, y, z in product(STATES, repeat=3):
        exterior = 1 if complement is None else complement[y][x]
        emit(
            tag, name, (*scope, x, y, z),
            left[x][z] * right[z][y] * exterior, whole[x][y] * exterior,
        )

    if complement is not None:
        trace = sum(whole[x][y] * complement[y][x] for x, y in product(STATES, repeat=2))
        for x, y in product(STATES, repeat=2):
            emit("ENDPOINT", name, (*scope, x, y), whole[x][y] * complement[y][x], trace)


def write_fixture(name):
    temporal, onsite, center, windows = slab_weights(name)
    matrices = [transfer(ratio, onsite[t + 1]) for t, ratio in enumerate(temporal)]
    for t, matrix in enumerate(matrices):
        for x, y in product(STATES, repeat=2):
            print("KERNEL", name, t, x, y, matrix[x][y])

    left, right = interval(matrices[:center]), interval(matrices[center:])
    bridge(name, (), left, right)
    for start, end in windows:
        bridge(name, (start, end), matrices[start], matrices[end - 1])
    reflected = interval([
        transfer(ratio, weight)
        for ratio, weight in reversed(list(zip(temporal, onsite[:-1], strict=True)))
    ])
    stiff = multiply(transfer((1024,) * 7, (3, 2)), transfer((2,) * 7, onsite[0]))
    bridge(name, ("reflection",), left, right, reflected)
    bridge(name, ("stiff",), left, right, stiff)

    open_right = list(map(sum, right))
    for x, z in product(STATES, repeat=2):
        emit(
            "OPEN", name, (x, z),
            left[x][z] * open_right[z],
            sum(left[x][y] * open_right[y] for y in STATES),
        )
    cyc_weights = [
        left[x][z] * right[z][x] for x, z in product(STATES, repeat=2)
    ]
    normalizer = sum(cyc_weights)
    for (x, z), weight in zip(product(STATES, repeat=2), cyc_weights, strict=True):
        emit("CYCLE", name, (x, z), weight, normalizer)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--stretch", action="store_true")
    fixtures = ("C",) if cli.parse_args().stretch else ("A", "B")
    for fixture in fixtures:
        write_fixture(fixture)
