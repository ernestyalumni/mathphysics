"""Independently validate the raw format emitted by the dispersion_scan example."""
import argparse
from collections import Counter
from decimal import Decimal
from hashlib import sha256
from itertools import product
import json
from math import isfinite
from pathlib import Path


def classes(length, dimensions):
    return Counter(tuple(sorted(min(i, length-i) for i in vector))
                   for vector in product(range(length), repeat=dimensions))


def audit(stream, *, length, period, coupling, seed, measurements, partial=False):
    expected = {"L": str(length), "T": str(period), "seed": str(seed),
                "therm": "2000", "bin": "100", "every": "5", "meas": str(measurements),
                "tmax": str(period//2), "levels": "0,4,8,16"}
    types = (b"G", b"P")
    catalog = {kind: classes(length, rank) for kind, rank in zip(types, (3, 2))}
    seen = {kind: set() for kind in types}
    kind_counts = {kind: len(catalog[kind]) for kind in types}
    records = [(kind, i) for kind in types for i in range(kind_counts[kind])] + [(b"GB", 0)]
    field_width = 10 * (period//2 + 1)
    digest = sha256()
    block = 0
    in_block = 0
    last_incomplete_bytes = 0
    line_index = 0
    catalog_complete = False
    for line_index, line in enumerate(stream, 1):
        digest.update(line)
        if not line.endswith(b"\n"):
            if partial and line_index > 1 and catalog_complete:
                last_incomplete_bytes = len(line)
                break
            raise ValueError(f"line {line_index} is truncated")
        if line_index == 1:
            fields = line.split()
            if fields[:2] != [b"#", b"dispersion_scan"]:
                raise ValueError("missing scanner header")
            pairs = [word.decode("ascii").split("=") for word in fields[2:]]
            metadata = dict(pairs)
            if (len(pairs) != len(metadata) or set(metadata) != set(expected) | {"beta"}
                    or any(metadata[k] != v for k,v in expected.items())
                    or Decimal(metadata["beta"]) != Decimal(str(coupling))):
                raise ValueError("scanner header differs from the scheduled parameters")
            continue
        if line.startswith(b"#"):
            fields = line.split()
            if catalog_complete or len(fields) < 5 or fields[1] not in types:
                raise ValueError(f"unexpected header at line {line_index}")
            kind = fields[1]
            index, *coordinates, count = map(int, fields[2:])
            key = tuple(coordinates)
            if (index != len(seen[kind]) or key in seen[kind] or key not in catalog[kind]
                    or catalog[kind][key] != count):
                raise ValueError(f"invalid momentum class or multiplicity at line {line_index}")
            seen[kind].add(key)
            continue
        if not catalog_complete:
            if any(seen[kind] != catalog[kind].keys() for kind in types):
                raise ValueError("incomplete momentum catalog")
            catalog_complete = True
        # The writer emits tab-separated values and one GB trailer for each block.
        columns = line.rstrip(b"\n").split(b"\t")
        kind, index = records[in_block]
        width = 4 if kind == b"GB" else field_width
        if len(columns) != 4+width or tuple(columns[:4]) != (kind,str(block).encode(),str(index).encode(),b"100"):
            raise ValueError(f"unexpected row, class, measurement count, or width at line {line_index}")
        if not all(isfinite(float(value)) for value in columns[4:]):
            raise ValueError(f"nonfinite correlator at line {line_index}")
        in_block += 1
        if in_block == len(records):
            block += 1
            in_block = 0
            if block > measurements//100:
                raise ValueError("more complete bins than scheduled")
    if line_index == 0:
        raise ValueError("empty stream")
    if not partial and (not catalog_complete or block != measurements//100 or in_block or last_incomplete_bytes):
        raise ValueError("stream does not contain the complete scheduled data")
    return dict(sha256=digest.hexdigest(), complete_bins=block, complete_measurements=100*block,
                trailing_complete_rows=in_block, trailing_bytes=last_incomplete_bytes,
                catalog_complete=catalog_complete, glueball_classes=kind_counts[b"G"],
                torelon_classes=kind_counts[b"P"], raw_momenta_per_direction=length**2)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path",type=Path)
    for name in ("length","period","seed","measurements"):
        parser.add_argument("--"+name,type=int,required=True)
    parser.add_argument("--coupling",required=True)
    parser.add_argument("--partial",action="store_true")
    args = vars(parser.parse_args())
    with args.pop("path").open("rb") as stream:
        print(json.dumps(audit(stream,**args),indent=2))
