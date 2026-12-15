"""Read the rectangular R504 mark stream and independently check its audit links."""

from itertools import product
from math import isfinite
from pathlib import Path
from struct import Struct, pack
import argparse

from qwen_cyclic import statistics

AUDITS = {0, 1, 15, 31, 63, 127, 255, 511}
EXTENTS = (8, 4, 4, 4)
BETA = (0, 8, 32)
EPS = 2e-12
FIELD = Struct("<8192d")
MARKS = Struct("<32d")
IDENTITY = pack("<dddd", 1.0, 0.0, 0.0, 0.0)


def layout():
    fixed = []
    for z, y, x, t in product(range(4), range(4), range(4), range(8)):
        odd = [i for i, v in enumerate((t, x, y, z)) if v % 2]
        rootward = odd[0] if odd else 4
        fixed.extend(direction < rootward or odd == [direction] for direction in range(4))
    marked = []
    for t, z, y, x in product(range(4), range(2), range(2), range(2)):
        coords = (2*t, 2*x+1, 2*y, 2*z)
        offsets = (1, 8, 32, 128)
        link = 4*sum(c*r for c, r in zip(coords, offsets)) + 2
        if fixed[link]:
            raise RuntimeError("mark points to a fixed link")
        marked.append(link)
    if len(set(marked)) != 32 or sum(fixed) != 608:
        raise RuntimeError("incorrect rectangular link layout")
    return fixed, marked


def header(handle):
    tag, cell, beta, replica, seed, l0, l1, l2, l3, burn, count, stride, marks, audit = (
        handle.readline().split()
    )
    cell, beta, replica, seed = tuple(map(int, (cell, beta, replica, seed)))
    if tag != b"R504" or not 0 <= cell < len(BETA) or beta != BETA[cell] or not 0 <= replica < 4:
        raise ValueError("wrong cell or replica")
    geom = tuple(map(int, (l0, l1, l2, l3)))
    run = tuple(map(int, (burn, count, stride, marks, audit)))
    if geom != EXTENTS or run != (4096, 512, 16, 32, 8):
        raise ValueError("wrong geometry or acquisition settings")
    if seed != 9504000000 + 10000*cell + 100*replica:
        raise ValueError("wrong seed")
    return cell, beta, replica


def audit_field(raw, beta, marks, fixed, marked):
    entries = FIELD.unpack(raw)
    for i, q in enumerate(zip(*(iter(entries),)*4)):
        if fixed[i] and raw[32*i:32*(i+1)] != IDENTITY:
            raise ValueError("fixed link changed")
        norm = sum(v*v for v in q)
        if not isfinite(norm) or abs(norm-1) > 1e-10:
            raise ValueError("invalid quaternion")
    for i, link in enumerate(marked):
        scalar = max(-1.0, min(1.0, entries[4*link]))
        recovered = min(1.0, beta*(1-scalar)) if beta else (1-scalar)/2
        if abs(recovered-marks[i]) > EPS:
            raise ValueError("mark reconstruction failed")
        yield i, marks[i], recovered


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stream", type=Path)
    args = parser.parse_args()
    fixed, marked = layout()
    with args.stream.open("rb") as handle:
        cell, beta, replica = header(handle)
        if args.stream.stat().st_size-handle.tell() != 655360:
            raise ValueError("wrong payload size")
        for frame in range(512):
            marks = MARKS.unpack(handle.read(MARKS.size))
            if not all(0 <= v <= 1 for v in marks):
                raise ValueError("mark outside probability range")
            planes = tuple(marks[8*t:8*(t+1)] for t in range(4))
            results = statistics(planes)
            if abs(results[2]-results[4]) > EPS:
                raise ValueError("cyclic identity failed")
            print("R504ROW", cell, replica, frame, *(format(x, ".17e") for x in results))
            if frame in AUDITS:
                raw = handle.read(FIELD.size)
                for i, old, recovered in audit_field(raw, beta, marks, fixed, marked):
                    print("R504AUDIT", cell, replica, frame, i, format(old, ".17e"),
                          format(recovered, ".17e"))
        if handle.read(1):
            raise ValueError("unexpected trailing bytes")


if __name__ == "__main__":
    main()
