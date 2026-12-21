#!/usr/bin/env python3
"""Independent Gaussian-integer reference for two frozen V1 synthetic fixtures."""

import argparse
import hashlib
import json
import math
import pathlib
import struct


CAPS = ((2, 81, 9, 2147483629), (5, 1296, 36, 2147483647))
PAIR = struct.Struct("<II")


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def multiply(x, y):
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def dot(left, right):
    value = (0, 0)
    for x, y in zip(left, right, strict=True):
        value = add(value, multiply(x, y))
    return value


def u(i):
    return (-(i + 1), 2 * i + 3), (-(2 * i + 5), i + 7)


def v(l):
    return (3 * l + 2, l + 1), (l + 4, 2 * l + 1)


def w(l):
    return (-(4 * l + 3), 3 * l + 5), (-(l + 8), 2 * l + 7)


def z(j):
    return (j + 6, 2 * j + 1), (3 * j + 1, j + 2)


def prime(p):
    if p < 2 or p % 2 == 0:
        return p == 2
    for d in range(3, math.isqrt(p) + 1, 2):
        if p % d == 0:
            return False
    return True


def pack_entry(value, p):
    return PAIR.pack(value[0] % p, value[1] % p)


def encoded_rows(left, right, p):
    for left_row in left:
        yield b"".join(pack_entry(dot(left_row, right_col), p)
                       for right_col in right)


def digest_rows(rows, expected):
    digest = hashlib.sha256()
    length = 0
    for row in rows:
        digest.update(row)
        length += len(row)
    if length != expected:
        raise ValueError("Encoded byte count mismatch")
    return digest.hexdigest()


def write_rows(path, rows, expected):
    digest = hashlib.sha256()
    length = 0
    with path.open("xb") as output:
        for row in rows:
            output.write(row)
            digest.update(row)
            length += len(row)
    if length != expected or path.stat().st_size != expected:
        raise ValueError("Output byte count mismatch")
    return digest.hexdigest()


def fixture(cap, m, k, p, output_directory):
    if p >= 2**32 or not prime(p):
        raise ValueError("Invalid registered prime")
    us = [u(i) for i in range(m)]
    vs = [v(l) for l in range(k)]
    ws = [w(l) for l in range(k)]
    zs = [z(j) for j in range(m)]

    # All arithmetic up to serialization is exact over Gaussian integers.
    # Form the four scalar sums S_ab = sum_l v_a(l) w_b(l).
    # The output C_ij = sum_b (sum_a u_a(i) S_ab) z_b(j).
    s = tuple(tuple(dot([row[a] for row in vs], [row[b] for row in ws])
                    for b in range(2)) for a in range(2))
    s_columns = tuple(zip(*s, strict=True))
    contracted_u = [tuple(dot(ui, column) for column in s_columns) for ui in us]

    a_bytes = PAIR.size * m * k
    b_bytes = PAIR.size * k * m
    c_bytes = PAIR.size * m * m
    a_digest = digest_rows(encoded_rows(us, vs, p), a_bytes)
    b_digest = digest_rows(encoded_rows(ws, zs, p), b_bytes)
    output = output_directory / f"cap{cap}-C.bin"
    c_digest = write_rows(output, encoded_rows(contracted_u, zs, p), c_bytes)

    return {
        "cap": cap,
        "m": m,
        "n": m,
        "k": k,
        "p": p,
        "A": {"bytes": a_bytes, "sha256": a_digest},
        "B": {"bytes": b_bytes, "sha256": b_digest},
        "C": {"bytes": c_bytes, "sha256": c_digest},
        "S": s,
        "S_mod_p": tuple(tuple((x % p, y % p) for x, y in row)
                         for row in s),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_directory", type=pathlib.Path)
    args = parser.parse_args()
    args.output_directory.mkdir(parents=False, exist_ok=False)
    results = [fixture(*cap, args.output_directory) for cap in CAPS]
    print(json.dumps(results, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
