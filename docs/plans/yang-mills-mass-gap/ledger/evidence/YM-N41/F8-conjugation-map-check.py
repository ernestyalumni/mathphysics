#!/usr/bin/env python3
"""Check the predicted rational total-color conjugation on both F4 map directions."""

import argparse
import csv
import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path


BASE_HEADER = (
    "n1", "p1", "q1", "n2", "p2", "q2", "n3", "p3", "q3",
    "tn1", "tn2", "tn3", "r1", "r2", "r3", "ell", "R", "A", "num", "den"
)
SEALS = {
    "forward": "c2e356a41bd1ded8ec1d2899930955b21a6f4f5bfb0e4e1c9c74f1597039e380",
    "inverse": "e863f084614daed3d84e63e544a51399bc4bf8580626ac55c4d462748d5f863a",
}
DIMENSIONS = (15, 21, 8, 1)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def raw_keys():
    local = [(n, p, q) for n in range(2)
             for p in range(n+1) for q in range(n+1)]
    return {sum(rims, ()) for rims in itertools.product(local, repeat=3)}


def total_keys():
    keys = set()
    for spins in itertools.product(range(2), repeat=3):
        for colors in itertools.product(*(range(0, 2*n+1, 2) for n in spins)):
            r, s, t = colors
            for ell in range(abs(r-s), r+s+1, 2):
                for R in range(abs(ell-t), ell+t+1, 2):
                    for A in range(R+1):
                        keys.add((*spins, *colors, ell, R, A))
    return keys


def mapping(path, inverse):
    rows = defaultdict(dict)
    previous = None
    count = 0
    with path.open(encoding="ascii", newline="") as stream:
        reader = csv.reader(stream)
        require(tuple(next(reader)) == BASE_HEADER, "map header")
        for row in reader:
            require(len(row) == len(BASE_HEADER), "map row width")
            keys = tuple(map(int, row[:18]))
            require(previous is None or keys > previous, "map order")
            previous = keys
            raw, total = keys[:9], keys[9:]
            key, value_key = (total, raw) if inverse else (raw, total)
            coefficient = F(int(row[18]), int(row[19]))
            require(str(coefficient.numerator) == row[18] and
                    str(coefficient.denominator) == row[19] and coefficient,
                    "invalid sparse rational")
            require(value_key not in rows[key], "duplicate map entry")
            rows[key][value_key] = coefficient
            count += 1
    require(count == 691, "map support")
    return dict(rows)


def compose(first, second):
    for source, entries in first.items():
        result = defaultdict(F)
        for intermediate, factor in entries.items():
            for dest, value in second[intermediate].items():
                result[dest] += factor*value
        require({dest: value for dest, value in result.items() if value}
                == {source: F(1)}, "inverse identity")


def raw_partner(key):
    partner = []
    phase = 0
    for j in range(0, 9, 3):
        n, p, q = key[j:j+3]
        partner.extend((n, n-p, n-q))
        phase += p+q
    return tuple(partner), (-1)**phase


def total_partner(key):
    R, A = key[-2:]
    return (*key[:-1], R-A), (-1)**A


def conjugate_row(entries, action):
    result = {}
    for key, value in entries.items():
        other, sign = action(key)
        require(other not in result, "conjugation is not a permutation")
        result[other] = sign*value
    return result


def scale_row(entries, sign):
    return {key: sign*value for key, value in entries.items()}


def verify(forward_path, inverse_path):
    require(digest(forward_path) == SEALS["forward"], "forward seal")
    require(digest(inverse_path) == SEALS["inverse"], "inverse seal")
    forward = mapping(forward_path, inverse=False)
    inverse = mapping(inverse_path, inverse=True)
    raw = raw_keys()
    total = total_keys()
    require(set(forward) == raw and set(inverse) == total and len(raw) == len(total) == 125,
            "source key coverage")
    require(all(set(row) <= total for row in forward.values()), "forward destination")
    require(all(set(row) <= raw for row in inverse.values()), "inverse destination")
    compose(forward, inverse)
    compose(inverse, forward)
    for key in raw:
        other, sign = raw_partner(key)
        require(raw_partner(other) == (key, sign), "raw involution")
        require(conjugate_row(forward[key], total_partner) == scale_row(forward[other], sign),
                "raw-to-total conjugation")
    center_counts = [0]*4
    bad_identity = 0
    for key in total:
        other, sign = total_partner(key)
        require(total_partner(other) == (key, sign), "total involution")
        transformed = conjugate_row(inverse[key], raw_partner)
        require(transformed == scale_row(inverse[other], sign),
                "total-to-raw conjugation")
        R, A = key[-2:]
        if 2*A == R:
            center_counts[R//2] += 1
            require(other == key and sign == (-1)**(R//2), "center parity")
            bad_identity += transformed != inverse[key]
    require(tuple(center_counts) == DIMENSIONS and bad_identity == 22,
            "center metric/identity mutation count")
    return {"seals": SEALS, "map_compositions": 250, "forward_conjugations": 125,
            "inverse_conjugations": 125, "center_counts": center_counts,
            "identity_mutation_rejections": bad_identity}


def main():
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--forward", required=True, type=Path)
    parser.add_argument("--inverse", required=True, type=Path)
    parser.add_argument("--report", required=True, type=Path)
    args = parser.parse_args()
    report = verify(args.forward, args.inverse)
    with args.report.open("x", encoding="ascii") as stream:
        json.dump(report, stream, indent=2, sort_keys=True)
        stream.write("\n")
    print("PASS 250 conjugation relations, 250 map identities and 45 center signs; 22 identity mutations rejected")


if __name__ == "__main__":
    main()
