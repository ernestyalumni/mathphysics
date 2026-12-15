#!/usr/bin/env python3
"""Quaternion reader for one registered R461 deleted-seam bridge chain."""

import argparse
from contextlib import nullcontext
from dataclasses import dataclass
import math
from pathlib import Path
import re
import sys


CELL_DATA = (
    ((4, 4, 4, 4), "0", 0, (0,), 64, 32, 4),
    ((4, 4, 4, 4), "0.5", 8, (0,), 1024, 128, 8),
    ((4, 4, 4, 4), "2.3898", 8, (0,), 4096, 128, 16),
    ((4, 4, 4, 4), "2.3898", 8, (0, 2), 4096, 128, 16),
    ((6, 12, 12, 12), "2.3235", 72, (0,), 4096, 128, 16),
    ((6, 12, 12, 12), "2.3235", 72, (0, 2), 4096, 128, 16),
)
SCI = re.compile(r"([+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+))[eE][+-]?[0-9]+")
AXES = range(4)
TAIL_REL = 2.0**-55


def require(condition, message):
    if not condition:
        raise ValueError(message)


def uints(fields, label):
    require(all(v.isascii() and v.isdecimal() for v in fields), f"{label}: expected unsigned integers")
    return tuple(map(int, fields))


def field_component(token, label):
    match = SCI.fullmatch(token)
    require(match is not None, f"{label}: quaternion component must be in scientific notation")
    digits = match[1].lstrip("+-").replace(".", "")
    significant = digits.lstrip("0") or digits
    require(len(significant) >= 17, f"{label}: quaternion component lacks decimal precision")
    value = float(token)
    require(math.isfinite(value), f"{label}: nonfinite quaternion component")
    return value


@dataclass(frozen=True)
class Chain:
    cell: int
    replica: int
    sides: tuple
    beta: float
    first: int
    offsets: tuple
    burn: int
    frames: int
    stride: int


def header(stream):
    fields = stream.readline().split()
    require(len(fields) == 14 and fields[0] == "R461", "invalid R461 chain header")
    cell, replica, seed, *sides = uints(fields[1:8], "chain header")
    require(cell in range(len(CELL_DATA)) and replica in range(4), "unregistered cell or replica")
    beta = float(fields[8])
    first, = uints(fields[9:10], "FIRST")
    offsets = uints(fields[10].split(","), "OFFSETS")
    burn, frames, stride = uints(fields[11:14], "burn, frames and stride")
    registered_sides, registered_beta, *registered_tail = CELL_DATA[cell]
    require(math.isfinite(beta) and beta == float(registered_beta)
            and tuple(sides) == registered_sides
            and (first, offsets, burn, frames, stride) == tuple(registered_tail),
            "header geometry, coupling or frame schedule differs from registration")
    require(seed == 9461000000 + 10000 * cell + 100 * replica, "wrong registered seed")
    return Chain(cell, replica, tuple(sides), beta, first, offsets, burn, frames, stride)


def shift(point, axis, step, sides):
    return tuple((coord + step) % sides[i] if i == axis else coord for i, coord in enumerate(point))


def face_factors(face, sides):
    anchor, i, j = face
    require(i < j, "plaquette axes are not in canonical order")
    return (
        (anchor + (i,), 1),
        (shift(anchor, i, 1, sides) + (j,), 1),
        (shift(anchor, j, 1, sides) + (i,), -1),
        (anchor + (j,), -1),
    )


def face_sign(face, chain, targets):
    anchor, i, j = face
    l0, l1, _, l3 = chain.sides
    if (i, j) != (0, 1) or anchor[:2] != (l0 - 1, l1 - 1):
        return 1
    index = anchor[2] * l3 + anchor[3]
    if index in targets:
        return 0
    return -1 if index < chain.first else 1


@dataclass(frozen=True)
class Detour:
    factors: tuple
    inverse_marked: bool


@dataclass(frozen=True)
class Hit:
    marked: tuple
    target: Detour
    retained: tuple


def patch(chain):
    l0, l1, l2, l3 = chain.sides
    indices = tuple(chain.first + offset for offset in chain.offsets)
    require(len(set(indices)) == len(indices) and all(0 <= j < l2 * l3 for j in indices),
            "invalid registered stack targets")
    anchors = tuple((l0 - 1, l1 - 1, *divmod(index, l3)) for index in indices)
    mark_set = {anchor + (0,) for anchor in anchors}
    target_faces = {(anchor, 0, 1) for anchor in anchors}
    zeros = set()
    expected_keys = set()
    plans = []

    for anchor in anchors:
        marked = anchor + (0,)
        retained = []
        target = None
        six_faces = tuple((start, 0, j) for j in AXES if j != 0
                          for start in (anchor, shift(anchor, j, -1, chain.sides)))
        require(len(set(six_faces)) == 6, "marked link does not have six indexed incident faces")
        for face in six_faces:
            factors = face_factors(face, chain.sides)
            keys = tuple(key for key, _ in factors)
            member = [index for index, key in enumerate(keys) if key in mark_set]
            require(len(set(keys)) == 4 and len(member) == 1 and keys[member[0]] == marked,
                    "unexpected marked-link member or shared plaquette")
            expected_keys.update(keys)
            pivot = member[0]
            detour = Detour(factors[pivot + 1:] + factors[:pivot], factors[pivot][1] == -1)
            sign = face_sign(face, chain, indices)
            require((sign == 0) == (face in target_faces), "deleted-plaquette sign mismatch")
            if sign == 0:
                require(face == (anchor, 0, 1) and not detour.inverse_marked and target is None,
                        "wrong marked direction or repeated target")
                target = detour
                zeros.add(face)
            else:
                retained.append((sign, detour))
        require(target is not None and len(retained) == 5, "incorrect retained staple count")
        plans.append(Hit(marked, target, tuple(retained)))
    require(zeros == target_faces, "registered deletions do not match the local patch")
    return tuple(sorted(expected_keys)), tuple(plans)


def conjugate(value):
    a, b, c, d = value
    return a, -b, -c, -d


def multiply(left, right):
    # Stored components represent q0 I + i q·sigma, giving a minus cross product.
    a, b, c, d = left
    e, f, g, h = right
    return (
        math.fsum((a * e, -b * f, -c * g, -d * h)),
        math.fsum((a * f, b * e, -c * h, d * g)),
        math.fsum((a * g, b * h, c * e, -d * f)),
        math.fsum((a * h, -b * g, c * f, d * e)),
    )


def staple(links, detour):
    factors = tuple(links[key] if sense == 1 else conjugate(links[key])
                    for key, sense in detour.factors)
    value = multiply(multiply(factors[0], factors[1]), factors[2])
    # For an inverse marked link, trace(U^-1 C) = trace(U C^-1).
    return conjugate(value) if detour.inverse_marked else value


def linked_quaternions(stream, frame_id, chain, expected_keys):
    prefix = f"cell {chain.cell}, replica {chain.replica}, frame {frame_id}"
    frame = stream.readline().split()
    update = chain.burn + (frame_id + 1) * chain.stride
    require(frame == ["FRAME", str(frame_id), str(update)], f"{prefix}: wrong ID or update counter")
    links = {}
    for key in expected_keys:
        fields = stream.readline().split()
        label = f"{prefix}, link {key}"
        require(len(fields) == 10 and fields[0] == "LINK", f"{label}: invalid LINK row")
        require(uints(fields[1:6], label) == key, f"{label}: missing, extra, or disordered link")
        value = tuple(field_component(token, label) for token in fields[6:])
        require(abs(math.hypot(*value) - 1.0) <= 1e-8, f"{label}: quaternion norm is outside tolerance")
        links[key] = value
    end = stream.readline().split()
    require(end == ["END", str(frame_id), str(len(expected_keys))], f"{prefix}: wrong END ID or count")
    return links


def lower_positive(value):
    return math.nextafter(value, 0.0)


def upper_positive(value):
    return math.nextafter(value, math.inf)


def q_series(x):
    """Q(x) = 2 I1(x)/x, with a directed geometric bound on the omitted tail."""
    require(math.isfinite(x) and x >= 0.0, "invalid Bessel argument")
    if x == 0.0:
        return 1.0
    half = 0.5 * x
    rough = half * half
    lo_half = lower_positive(half)
    hi_half = upper_positive(half)
    lo_y = lower_positive(lo_half * lo_half)
    hi_y = upper_positive(hi_half * hi_half)

    term = lo_term = hi_term = lo_sum = 1.0
    terms = [term]
    for k in range(256):
        divisor = (k + 1) * (k + 2)
        next_hi = upper_positive(upper_positive(hi_term * hi_y) / divisor)
        later_ratio_hi = upper_positive(hi_y / ((k + 2) * (k + 3)))
        # After the first omitted term the ratios decrease. This upper
        # bound uses only positive operations and a lower denominator.
        if later_ratio_hi < 1.0:
            gap_lo = lower_positive(1.0 - later_ratio_hi)
            if gap_lo > 0.0:
                tail_hi = upper_positive(next_hi / gap_lo)
                if tail_hi <= lower_positive(TAIL_REL * lo_sum):
                    return math.fsum(terms)
        lo_term = lower_positive(lower_positive(lo_term * lo_y) / divisor)
        hi_term = next_hi
        lo_sum = lower_positive(lo_sum + lo_term)
        term = term * rough / divisor
        terms.append(term)
    raise ValueError("positive Bessel series failed the certified tail check")


def bridge(links, plans, beta):
    raw_traces = []
    minus = plus = 1.0
    for plan in plans:
        target = staple(links, plan.target)
        raw_traces.append(multiply(links[plan.marked], target)[0])
        signed = tuple((sign, staple(links, detour)) for sign, detour in plan.retained)
        background = tuple(math.fsum(sign * value[i] for sign, value in signed) for i in AXES)
        denominator = q_series(beta * math.hypot(*background))
        delta_minus = tuple(a - b for a, b in zip(background, target))
        delta_plus = tuple(a + b for a, b in zip(background, target))
        minus *= q_series(beta * math.hypot(*delta_minus)) / denominator
        plus *= q_series(beta * math.hypot(*delta_plus)) / denominator
    exponent = beta * math.fsum(raw_traces)
    values = math.exp(-exponent), math.exp(exponent), minus, plus
    require(all(math.isfinite(value) and value > 0.0 for value in values),
            "invalid raw or conditioned bridge factor")
    return values


def reduce(stream):
    chain = header(stream)
    expected_keys, plans = patch(chain)
    output = []
    for frame_id in range(chain.frames):
        links = linked_quaternions(stream, frame_id, chain, expected_keys)
        values = bridge(links, plans, chain.beta)
        require(chain.cell != 0 or values == (1.0, 1.0, 1.0, 1.0), "beta-zero weights are not unity")
        output.append((frame_id, values))
    require(stream.readline().split() == ["DONE", str(chain.frames)], "wrong DONE count")
    require(not stream.readline(), "extra data after the DONE footer")
    for frame_id, values in output:
        print("bridge", chain.cell, chain.replica, frame_id, *(f"{value:.17e}" for value in values))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chain", nargs="?", default="-", help="one private raw chain, or - for stdin")
    args = parser.parse_args()
    source = nullcontext(sys.stdin) if args.chain == "-" else Path(args.chain).open(encoding="ascii")
    with source as stream:
        reduce(stream)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        raise SystemExit(2) from error
