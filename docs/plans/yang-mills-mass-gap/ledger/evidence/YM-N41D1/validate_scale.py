#!/usr/bin/env python3
"""V1: one registered dense modular GEMM shape per invocation."""
import argparse
import ctypes as ct
import hashlib
import json
from pathlib import Path
import sys

SHAPES = {
    "cap2": (81, 81, 9, 2147483629),
    "cap5": (1296, 1296, 36, 2147483647),
}
DEVICE_CAP = 512 * 1024 * 1024


class Residue(ct.Structure):
    _fields_ = [("re", ct.c_uint32), ("im", ct.c_uint32)]


PR = ct.POINTER(Residue)
SZ = ct.c_size_t


def plus(a, b):
    return a[0] + b[0], a[1] + b[1]


def times(a, b):
    return a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0]


def u0(i):
    return -(i + 1), 2*i + 3


def u1(i):
    return -(2*i + 5), i + 7


def v0(l):
    return 3*l + 2, l + 1


def v1(l):
    return l + 4, 2*l + 1


def w0(l):
    return -(4*l + 3), 3*l + 5


def w1(l):
    return -(l + 8), 2*l + 7


def z0(j):
    return j + 6, 2*j + 1


def z1(j):
    return 3*j + 1, j + 2


def make_a(m, k, p):
    values = (Residue(re % p, im % p)
              for i in range(m) for l in range(k)
              for re, im in [plus(times(u0(i), v0(l)), times(u1(i), v1(l)))])
    return (Residue * (m*k))(*values)


def make_b(k, n, p):
    values = (Residue(re % p, im % p)
              for l in range(k) for j in range(n)
              for re, im in [plus(times(w0(l), z0(j)), times(w1(l), z1(j)))])
    return (Residue * (k*n))(*values)


def raw_bytes(array):
    # The registered output is explicitly little-endian uint32 pairs.
    if sys.byteorder != "little" or ct.sizeof(Residue) != 8:
        raise ValueError("unsupported host residue layout")
    return ct.string_at(ct.addressof(array), ct.sizeof(array))


def sha(array):
    return hashlib.sha256(raw_bytes(array)).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", help="frozen V0 modular shared library")
    parser.add_argument("shape", choices=SHAPES)
    parser.add_argument("output", type=Path,
                        help="new binary output file (no overwrite)")
    args = parser.parse_args()

    m, n, k, p = SHAPES[args.shape]
    partial = args.output.with_name(args.output.name + ".part")
    if args.output.exists() or partial.exists():
        parser.error("output or its partial file already exists")
    a = make_a(m, k, p)
    b = make_b(k, n, p)
    for array in (a, b):
        if not all(p - 1_000_000 <= item.re < p and item.im < p for item in array):
            raise ValueError("input is not a canonical near-prime residue")
    out = (Residue * (m*n))()
    explicit_device_bytes = 8 * (m*k + k*n + m*n)

    library = ct.CDLL(args.library)
    gemm = library.n41_mod_gemm
    gemm.argtypes = [ct.c_uint32, SZ, SZ, SZ, ct.c_uint,
                     PR, PR, PR, SZ]
    gemm.restype = ct.c_int

    input_hashes = {"a_sha256": sha(a), "b_sha256": sha(b)}
    status = gemm(p, m, n, k, 0, a, b, out, DEVICE_CAP)
    report = {
        "shape": args.shape, "m": m, "n": n, "k": k, "prime": p,
        "flags": 0, "status": status, "explicit_device_bytes": explicit_device_bytes,
        **input_hashes,
    }
    if status != 0:
        print(json.dumps(report, sort_keys=True))
        return 1
    if not all(item.re < p and item.im < p for item in out):
        report["canonical_output"] = False
        print(json.dumps(report, sort_keys=True))
        return 1

    payload = raw_bytes(out)
    if len(payload) != 8*m*n:
        raise ValueError("wrong output byte length")
    with partial.open("xb") as stream:
        stream.write(payload)
    # Exclusive create above and the prior complete-output check protect the
    # registered fresh run. Parent controls the isolated scratch directory.
    partial.rename(args.output)
    report.update(canonical_output=True, output_bytes=len(payload),
                  output_sha256=hashlib.sha256(payload).hexdigest())
    print(json.dumps(report, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
