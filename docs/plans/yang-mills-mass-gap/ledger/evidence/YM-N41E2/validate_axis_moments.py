"""Frozen manufactured-input validation of E2. No physical coefficients."""
import argparse
import csv
import ctypes as C
import itertools
import math
from pathlib import Path


PRIMES = (2147483647, 2147483629, 2147483587)
CLEARING = 3**8 * 5**7
BOUND = 10**25
DEVICE_CAP = 512 * 1024 * 1024
MOMENTS = ("M", "Z", "U", "V", "U0", "V0")
FIXTURES = ("toy", "toy-zero-G", "cap2")
INVALID_NAMES = ("bad-prime", "zero-y", "null-map", "short-cap",
                 "bad-shape", "bad-offset", "bad-column", "duplicate-column",
                 "descending-column", "bad-residue")


class Residue(C.Structure):
    _fields_ = [("re", C.c_uint32), ("im", C.c_uint32)]


class HostMap(C.Structure):
    _fields_ = [("source", C.c_size_t), ("target", C.c_size_t),
                ("nnz", C.c_size_t), ("row_ptr", C.POINTER(C.c_uint64)),
                ("column", C.POINTER(C.c_uint32)), ("value", C.POINTER(Residue))]


class SparseMap:
    def __init__(self, source, rows):
        offsets, columns, values = [0], [], []
        for row in rows:
            for col, z in row:
                if z != (0, 0):
                    columns.append(col)
                    values.append(Residue(*z))
            offsets.append(len(columns))
        self.offsets = (C.c_uint64 * len(offsets))(*offsets)
        self.columns = (C.c_uint32 * len(columns))(*columns)
        self.values = (Residue * len(values))(*values)
        columns_pointer = self.columns if columns else None
        values_pointer = self.values if values else None
        self.descriptor = HostMap(source, len(rows), len(values), self.offsets,
                                  columns_pointer, values_pointer)

    @property
    def bytes(self):
        return 8 * len(self.offsets) + 12 * len(self.values)


def centered_remainder(x, m):
    return x % m - m // 2


def residue(real_num, imag_num, denominator, p):
    inv = pow(denominator, -1, p)
    return real_num * inv % p, imag_num * inv % p


def multiply(a, b, p):
    return ((a[0] * b[0] - a[1] * b[1]) % p,
            (a[0] * b[1] + a[1] * b[0]) % p)


def add(a, b, p):
    return (a[0] + b[0]) % p, (a[1] + b[1]) % p


def factor(ordinary, t, axis, j, p):
    if ordinary:
        real = centered_remainder(j * (2 * axis + 3) + t + 2 * axis + 1, 5)
        imag = centered_remainder(j * (axis + 2) + 3 * t + axis + 1, 5)
    else:
        real = centered_remainder(j * (axis + 4) + 2 * t + axis + 2, 5)
        imag = centered_remainder(j * (2 * axis + 1) + t + 3 * axis + 4, 5)
    return residue(real, imag, 3, p)


def rank_two_tensor(shape, ordinary, p):
    factors = [[[factor(ordinary, t, axis, j, p) for j in range(length)]
                for axis, length in enumerate(shape)] for t in range(2)]
    values = (Residue * math.prod(shape))()
    for flat, indices in enumerate(itertools.product(*(range(n) for n in shape))):
        total = (0, 0)
        for term in factors:
            value = (1, 0)
            for axis, j in enumerate(indices):
                value = multiply(value, term[axis][j], p)
            total = add(total, value, p)
        values[flat] = Residue(*total)
    return values


def toy_tensor(length, ordinary, p):
    values = (Residue * length)()
    for u in range(length):
        if ordinary:
            a = centered_remainder(5 * u + 1, 7)
            b = centered_remainder(3 * u + 4, 5)
        else:
            a = centered_remainder(4 * u + 3, 5)
            b = centered_remainder(3 * u + 2, 5)
        values[u] = Residue(*residue(a, b, 3, p))
    return values


def square_map(n, seed, p, fixture):
    rows = []
    for i in range(n):
        row = []
        for j in range(max(0, i - 1), min(n, i + 2)):
            if seed == 2 and (fixture == "toy-zero-G" or
                              fixture == "cap2" and (i == 142 or j == 142)):
                continue
            a, b = min(i, j), max(i, j)
            real = centered_remainder(2 * a + 3 * b + seed, 5)
            imag = centered_remainder(3 * a + 4 * b + 2 * seed + 1, 5)
            row.append((j, residue(real, imag, 5, p)))
        rows.append(row)
    return SparseMap(n, rows)


def mean_map(n, seed, p):
    row = []
    for j in range(n):
        real = centered_remainder(3 * j + seed, 5)
        imag = centered_remainder(4 * j + 2 * seed, 5)
        row.append((j, residue(real, imag, 5, p)))
    return SparseMap(n, [row])


class Inputs:
    def __init__(self, fixture, p):
        self.p = p
        if fixture == "cap2":
            self.y, self.g, self.projected = 14, 285, 216
            self.h = rank_two_tensor((self.y,) * 3 + (self.g,), True, p)
            self.ph = rank_two_tensor((self.projected, self.g), False, p)
        else:
            self.y, self.g, self.projected = 2, 3, 2
            self.h = toy_tensor(self.y**3 * self.g, True, p)
            self.ph = toy_tensor(self.projected * self.g, False, p)
        self.wy = square_map(self.y, 1, p, fixture)
        self.gg = square_map(self.g, 2, p, fixture)
        self.w0 = square_map(self.projected, 3, p, fixture)
        self.my = mean_map(self.y, 4, p)
        self.mg = mean_map(self.g, 5, p)
        self.maps = self.wy, self.gg, self.w0, self.my, self.mg

    @property
    def bytes(self):
        full, proj = len(self.h), len(self.ph)
        work = max(full, proj)
        saved = max(self.y**3, self.g, self.projected)
        partials = (work + 4095) // 4096
        return 8 * (full + proj + 2 * work + saved + partials) + sum(
            m.bytes for m in self.maps)

    def call(self, function, mutation=None):
        arguments = [self.p, self.y, self.g, self.projected, self.h, self.ph]
        pointers = [C.byref(m.descriptor) for m in self.maps]
        cap = DEVICE_CAP
        wy = self.wy
        if mutation == "bad-prime":
            arguments[0] = 2147483646
        elif mutation == "zero-y":
            arguments[1] = 0
        elif mutation == "null-map":
            pointers[0] = None
        elif mutation == "short-cap":
            cap = self.bytes - 1
        elif mutation == "bad-shape":
            wy.descriptor.source = self.y + 1
        elif mutation == "bad-offset":
            wy.offsets[-1] += 1
        elif mutation == "bad-column":
            wy.columns[0] = self.y
        elif mutation == "duplicate-column":
            wy.columns[1] = wy.columns[0]
        elif mutation == "descending-column":
            first, second = wy.columns[0], wy.columns[1]
            wy.columns[0], wy.columns[1] = second, first
        elif mutation == "bad-residue":
            self.h[0].re = self.p
        elif mutation is not None:
            raise ValueError(mutation)
        out = (Residue * 6)(*[Residue(123, 456) for _ in MOMENTS])
        status = function(*arguments, *pointers, out, cap)
        return status, [(a.re, a.im) for a in out], arguments[0]


def prime(n):
    return n >= 3 and n % 2 == 1 and all(n % d for d in range(3, math.isqrt(n) + 1, 2))


def scaled_crt(residues):
    x, modulus = 0, 1
    for a, p in zip(residues, PRIMES):
        a = a * CLEARING % p
        x += modulus * ((a - x) * pow(modulus, -1, p) % p)
        modulus *= p
    if x > modulus // 2:
        x -= modulus
    if abs(x) > BOUND:
        raise RuntimeError("CRT value exceeds declared integer bound")
    return x


def load_function(so):
    library = C.CDLL(str(Path(so).resolve()))
    function = library.n41_axis_moments
    function.argtypes = ([C.c_uint32] + [C.c_size_t] * 3 +
                         [C.POINTER(Residue)] * 2 +
                         [C.POINTER(HostMap)] * 5 +
                         [C.POINTER(Residue), C.c_size_t])
    function.restype = C.c_int
    return function


def main(library, output):
    if (len(set(PRIMES)) != len(PRIMES) or
            not all(prime(p) and math.gcd(CLEARING, p) == 1 for p in PRIMES) or
            math.prod(PRIMES) <= 2 * BOUND):
        raise RuntimeError("invalid preregistered CRT prime inventory")
    function = load_function(library)
    with Path(output).open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("kind", "fixture", "p", "status", "index", "re", "im"))
        for fixture in FIXTURES:
            all_rows = []
            for p in PRIMES:
                inputs = Inputs(fixture, p)
                if inputs.bytes > 20829608:
                    raise RuntimeError("consumer allocation exceeds declared shape bound")
                status, rows, _ = inputs.call(function)
                for name, row in zip(MOMENTS, rows):
                    writer.writerow(("residue", fixture, p, status, name, *row))
                stream.flush()
                if status != 0:
                    raise RuntimeError(f"consumer failed for {fixture} at {p}: {status}")
                all_rows.append(rows)
                del inputs
            for j, name in enumerate(MOMENTS):
                real = scaled_crt([row[j][0] for row in all_rows])
                imag = scaled_crt([row[j][1] for row in all_rows])
                writer.writerow(("crt", fixture, 0, 0, name, real, imag))
            stream.flush()
        for mutation in INVALID_NAMES:
            inputs = Inputs("toy", PRIMES[0])
            status, rows, supplied_prime = inputs.call(function, mutation)
            writer.writerow(("invalid", mutation, supplied_prime, status, "-", "", ""))
            stream.flush()
            if status != 2 or any(row != (123, 456) for row in rows):
                raise RuntimeError(f"malformed input was not rejected cleanly: {mutation}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("library")
    parser.add_argument("output")
    args = parser.parse_args()
    main(args.library, args.output)

