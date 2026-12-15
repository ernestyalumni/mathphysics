#!/usr/bin/env python3
"""Validate one registered R453 mask stream and classify compatibility over GF(2)."""

import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import isfinite, prod
from pathlib import Path
import re
import sys
from time import perf_counter


AXES = tuple(range(4))
PLANES = tuple(combinations(AXES, 2))
CELLS = (
    ((4, 4, 4, 4), 64, 32, 4),
    ((2, 2, 2, 2), 512, 128, 8),
    ((4, 4, 4, 4), 4096, 128, 16),
    ((6, 12, 12, 12), 4096, 128, 16),
)
XOR_CAP = 25_000_000
BYTE_BITS = tuple(tuple(bit for bit in range(8) if value & (1 << bit))
                  for value in range(256))
LOWER_HEX = re.compile(r"[0-9a-f]+")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def decimal(value):
    return value.isascii() and value.isdecimal()


def nonnegative(value):
    if not decimal(value):
        raise argparse.ArgumentTypeError("expected an unsigned decimal integer")
    return int(value)


def wall_seconds(value):
    seconds = float(value)
    if not isfinite(seconds) or seconds <= 0:
        raise argparse.ArgumentTypeError("expected positive finite seconds")
    return seconds


@dataclass(frozen=True)
class Chain:
    cell: int
    twist: int
    replica: int
    sides: tuple
    burn: int
    frames: int
    stride: int

    @property
    def label(self):
        return f"cell={self.cell} c={self.twist} r={self.replica}"


def header(stream):
    fields = stream.readline().split()
    require(len(fields) == 11 and fields[0] == "R453" and all(map(decimal, fields[1:])),
            f"{stream.name}: invalid registered header")
    cell, twist, replica, seed, l0, l1, l2, l3, frames, stride = map(int, fields[1:])
    require(0 <= cell < len(CELLS) and twist in (0, 1) and replica in range(4),
            f"{stream.name}: unregistered cell, twist or replica")
    sides, burn, want_frames, want_stride = CELLS[cell]
    want_seed = 9453000000 + 10000 * cell + 1000 * twist + 100 * replica
    require((l0, l1, l2, l3) == sides and (frames, stride, seed) == (want_frames, want_stride, want_seed),
            f"{stream.name}: sides, frames, stride or seed differ from registration")
    return Chain(cell, twist, replica, sides, burn, frames, stride)


@dataclass(frozen=True)
class Geometry:
    rows: tuple
    seam: frozenset
    seam_mask: int
    witnesses: tuple


def coordinates(site, sides, strides):
    return tuple((site // strides[axis]) % sides[axis] for axis in AXES)


def incidences_odd(entries):
    odd = set()
    for value in entries:
        if value in odd:
            odd.remove(value)
        else:
            odd.add(value)
    return odd


def geometry(sides):
    """Build external site-major incidences, without reading sampler topology."""
    volume = prod(sides)
    strides = tuple(prod(sides[axis + 1:]) for axis in AXES)
    coords = tuple(coordinates(site, sides, strides) for site in range(volume))
    neighbors = tuple(
        tuple(site + stride if position[axis] + 1 < sides[axis] else site - (sides[axis] - 1) * stride
              for axis, stride in enumerate(strides))
        for site, position in enumerate(coords)
    )

    rows = []
    seam = set()
    plane_count = sides[2] * sides[3]
    plane_masks = [0] * plane_count
    plane_boundaries = [set() for _ in range(plane_count)]
    for site, position in enumerate(coords):
        for i, j in PLANES:
            face = len(rows)
            links = (4 * site + i, 4 * neighbors[site][i] + j,
                     4 * neighbors[site][j] + i, 4 * site + j)
            row = incidences_odd(links)
            boundary = incidences_odd(endpoint for link in row
                                      for endpoint in (link // 4, neighbors[link // 4][link % 4]))
            require(len(row) == 4 and not boundary,
                    f"external face {face} does not have the registered closed four-link incidence")
            rows.append(tuple(sorted(row)))

            if (i, j) == (0, 1):
                transverse = position[2] * sides[3] + position[3]
                plane_masks[transverse] |= 1 << face
                plane_boundaries[transverse].symmetric_difference_update(row)
                if position[0] == sides[0] - 1 and position[1] == sides[1] - 1:
                    seam.add(face)

    seam_mask = sum(1 << face for face in seam)
    require(len(rows) == len(PLANES) * volume and len(seam) == plane_count,
            "wrong external face count or 01 stack size")
    require(all(mask.bit_count() == sides[0] * sides[1]
                and (mask & seam_mask).bit_count() == 1 and not boundary
                for mask, boundary in zip(plane_masks, plane_boundaries)),
            "coordinate 01 plane failed the closed-odd witness control")
    return Geometry(tuple(rows), frozenset(seam), seam_mask, tuple(plane_masks))


@dataclass(frozen=True)
class Mask:
    count: int
    active: bytes
    word: int
    witness: bool


def read_mask(stream, chain, topology, frame_id):
    fields = stream.readline().split()
    prefix = f"{stream.name}: frame {frame_id}"
    require(len(fields) == 5 and all(map(decimal, fields[:4])),
            f"{prefix}: invalid frame record")
    index, update, reported_count, reported_witness = map(int, fields[:4])
    require(index == frame_id and update == chain.burn + (frame_id + 1) * chain.stride,
            f"{prefix}: wrong frame index or complete-update counter")
    require(reported_witness in (0, 1), f"{prefix}: invalid witness bit")
    face_count = len(topology.rows)
    nbytes = (face_count + 7) // 8
    hexadecimal = fields[4]
    require(len(hexadecimal) == 2 * nbytes and LOWER_HEX.fullmatch(hexadecimal),
            f"{prefix}: expected exactly {nbytes} lowercase hexadecimal bytes")
    active = bytes.fromhex(hexadecimal)
    word = int.from_bytes(active, byteorder="little")
    require(not word >> face_count, f"{prefix}: unused high face bits are not zero")
    count = word.bit_count()
    require(count == reported_count, f"{prefix}: active-face count disagrees with HEX")
    require(chain.cell != 0 or count == 0, f"{prefix}: beta-zero frame must be uniformly inactive")
    witness = any(word & plane == plane for plane in topology.witnesses)
    require(witness == bool(reported_witness), f"{prefix}: external plane-witness mismatch")
    return Mask(count, active, word, witness)


def face_indices(active):
    for byte_index, value in enumerate(active):
        for bit in BYTE_BITS[value]:
            yield 8 * byte_index + bit


@dataclass(frozen=True)
class Decision:
    status: str
    reason: str
    xor_work: int = 0
    seconds: float = 0.0


def sparse_solve(mask, topology, budget, deadline):
    started = perf_counter()
    pivots = {}
    work = 0
    for face in face_indices(mask.active):
        if deadline is not None and perf_counter() >= deadline:
            return Decision("unknown", "wall", work, perf_counter() - started)
        row = set(topology.rows[face])
        rhs = face in topology.seam
        while row:
            pivot = max(row)
            previous = pivots.get(pivot)
            if previous is None:
                pivots[pivot] = tuple(row), rhs
                break
            old_row, old_rhs = previous
            attempted = len(row) + len(old_row)
            if work + attempted > budget:
                return Decision("unknown", "xor_budget", work, perf_counter() - started)
            work += attempted
            row.symmetric_difference_update(old_row)
            rhs ^= old_rhs
            if deadline is not None and perf_counter() >= deadline:
                return Decision("unknown", "wall", work, perf_counter() - started)
        else:
            if rhs:
                return Decision("no", "contradiction", work, perf_counter() - started)
    return Decision("yes", "eliminated", work, perf_counter() - started)


def decide(mask, topology, frame_id, first, budget, deadline):
    if mask.witness:
        return Decision("no", "plane")
    if not mask.word & topology.seam_mask:
        return Decision("yes", "zero_rhs")
    if first is not None and frame_id >= first:
        return Decision("unknown", "first_limit")
    return sparse_solve(mask, topology, budget, deadline)


def summary(chain, topology, records, part):
    statuses = Counter(decision.status for _, decision in records)
    reasons = Counter(decision.reason for _, decision in records)
    count = len(records)
    witness = sum(mask.witness for mask, _ in records)
    active = sum(mask.count for mask, _ in records)
    exact_yes = statuses["yes"]
    upper_yes = exact_yes + statuses["unknown"]
    durations = [decision.seconds for _, decision in records]
    work = sum(decision.xor_work for _, decision in records)
    reason_text = ",".join(f"{tag}={reasons[tag]}" for tag in sorted(reasons))
    print(f"chain {chain.label} part={part} compatible=[{exact_yes},{upper_yes}]/{count} "
          f"witness={witness}/{count} active_fraction={Fraction(active, count * len(topology.rows))} "
          f"xor_inputs={work} solver_s={sum(durations):.6f} "
          f"max_solver_s={max(durations):.6f} reasons={reason_text}", file=sys.stderr)


def reduce(stream, first, budget, wall):
    start = perf_counter()
    deadline = None if wall is None else start + wall
    chain = header(stream)
    topology = geometry(chain.sides)
    records = []
    for frame_id in range(chain.frames):
        mask = read_mask(stream, chain, topology, frame_id)
        decision = decide(mask, topology, frame_id, first, budget, deadline)
        records.append((mask, decision))
    require(stream.readline().split() == ["DONE", str(chain.frames)],
            f"{stream.name}: missing or wrong registered footer")
    require(not stream.readline(), f"{stream.name}: extra data after the footer")
    for frame_id, (mask, decision) in enumerate(records):
        print("frame", chain.cell, chain.twist, chain.replica, frame_id,
              int(mask.witness), decision.status)

    midpoint = chain.frames // 2
    summary(chain, topology, records, "all")
    summary(chain, topology, records[:midpoint], "first_half")
    summary(chain, topology, records[midpoint:], "second_half")
    print(f"run {chain.label} max_xor_inputs_per_frame={budget} "
          f"first={first if first is not None else 'all'} "
          f"wall_cap_s={wall if wall is not None else 'none'} "
          f"elapsed_s={perf_counter() - start:.6f}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("maskfile", type=Path, help="one complete registered chain stream")
    parser.add_argument("--first", type=nonnegative,
                        help="attempt sparse elimination only for these first frame IDs")
    parser.add_argument("--xor-budget", type=nonnegative, default=XOR_CAP,
                        help="per-frame sum of input index lengths, at most the registered cap")
    parser.add_argument("--wall-seconds", type=wall_seconds,
                        help="optional per-chain elapsed cap on sparse elimination")
    args = parser.parse_args()
    if args.xor_budget > XOR_CAP:
        parser.error(f"--xor-budget must be at most {XOR_CAP}")
    with args.maskfile.open(encoding="ascii") as stream:
        reduce(stream, args.first, args.xor_budget, args.wall_seconds)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        raise SystemExit(2) from error
