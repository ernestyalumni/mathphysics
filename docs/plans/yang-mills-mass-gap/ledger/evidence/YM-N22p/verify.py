#!/usr/bin/env python3
"""Verify the registered G6 sampler fixture without decoding its observables."""

import argparse
from hashlib import sha256
from pathlib import Path

HEADER = b"N20v1 n=6 beta=2.3235 seed=6240900001 start=hot warm=4096 draws=512 stride=8\n"
ROW_BYTES = 1804
COUNT = 512


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_stream(path):
    data = path.read_bytes()
    require(data.startswith(HEADER), f"{path.name}: wrong header")
    records = memoryview(data)[len(HEADER):]
    require(len(records) == ROW_BYTES * COUNT, f"{path.name}: wrong body length")
    for i in range(COUNT):
        offset = i * ROW_BYTES
        unit = int.from_bytes(records[offset:offset + 4], byteorder="little")
        require(unit == 4096 + 8 * (i + 1), f"{path.name}: wrong update at record {i + 1}")
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("desktop", type=Path)
    parser.add_argument("laptop", type=Path)
    args = parser.parse_args()
    desktop, laptop = (read_stream(path) for path in (args.desktop, args.laptop))
    for label, data in (("desktop", desktop), ("laptop", laptop)):
        print(label, len(data), sha256(data).hexdigest(), sep="\t")
    if desktop != laptop:
        i = next(i for i, (x, y) in enumerate(zip(desktop, laptop)) if x != y)
        row, offset = divmod(i - len(HEADER), ROW_BYTES)
        raise ValueError(f"first differing byte {i} (record {row + 1}, byte {offset})")
    print("byte_match\t512 records")


if __name__ == "__main__":
    main()
