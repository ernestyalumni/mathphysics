#!/usr/bin/env python3
"""Registered N41D1 GPU primitive fixtures; no recoupling or physical moments."""
import argparse
import csv
import ctypes as ct
import sys

PRIMES = (101, 2147483647)
DEVICE_CAP = 512 * 1024 * 1024
CRT_BOUND = 64
FIELDS = ("kind", "fixture", "p", "ta", "ca", "tb", "cb", "batch",
          "row", "col", "re", "im", "status")


class Residue(ct.Structure):
    _fields_ = [("re", ct.c_uint32), ("im", ct.c_uint32)]


PR = ct.POINTER(Residue)
PU64 = ct.POINTER(ct.c_uint64)
PU32 = ct.POINTER(ct.c_uint32)
SZ = ct.c_size_t

HAND_A = [[(1, 2), (3, -1)], [(0, 1), (-2, 4)]]
HAND_B = [[(2, -1), (-1, 0)], [(5, 3), (2, 2)]]
HAND_AB = [[(22, 7), (7, 2)], [(-21, 16), (-12, 3)]]
HAND_INPUT = [
    [[(1, 1), (2, -1)], [(3, 0), (-1, 2)], [(4, -1), (-2, 0)]],
    [[(-3, 1), (0, 0)], [(2, 1), (5, 0)], [(1, -1), (-4, 2)]],
]
HAND_CSR = [
    [(0, (1, 0)), (1, (0, -2))],
    [(1, (3, 1)), (2, (4, 0))],
    [],
]
HAND_CSR_EXPECTED = [
    [[(1, -5), (6, 1)], [(25, -1), (-13, 5)], [(0, 0), (0, 0)]],
    [[(-1, -3), (0, -10)], [(9, 1), (-1, 13)], [(0, 0), (0, 0)]],
]


def transpose(matrix):
    return [list(column) for column in zip(*matrix)]


def matrix_flat(matrix):
    return [value for row in matrix for value in row]


def tensor_flat(tensor):
    return [value for matrix in tensor for row in matrix for value in row]


def canonical(values, p):
    return [(re % p, im % p) for re, im in values]


def residue_array(values, p):
    residues = canonical(values, p)
    return (Residue * len(residues))(*(Residue(*value) for value in residues))


def raw_pairs(array):
    return [(value.re, value.im) for value in array]


def csr_arrays(rows, p):
    offsets = [0]
    columns = []
    values = []
    for row in rows:
        for column, value in row:
            columns.append(column)
            values.append(value)
        offsets.append(len(columns))
    row_ptr = (ct.c_uint64 * len(offsets))(*offsets)
    column = (ct.c_uint32 * len(columns))(*columns) if columns else None
    value = residue_array(values, p) if values else None
    return row_ptr, column, value, len(columns)


def signed_crt(residues, primes, bound):
    if len(residues) != len(primes) or not primes:
        raise ValueError("invalid residue list")
    value, modulus = 0, 1
    for residue, prime in zip(residues, primes):
        if not 0 <= residue < prime:
            raise ValueError("noncanonical CRT input")
        correction = ((residue - value) * pow(modulus, -1, prime)) % prime
        value += modulus * correction
        modulus *= prime
    if modulus <= 2 * bound:
        raise ValueError("insufficient signed reconstruction modulus")
    if 2 * value > modulus:
        value -= modulus
    if abs(value) > bound:
        raise ValueError("signed reconstruction exceeds declared bound")
    return value


class Validation:
    def __init__(self, library, cap):
        self.library = ct.CDLL(library)
        self.gemm = self.library.n41_mod_gemm
        self.gemm.argtypes = [ct.c_uint32, SZ, SZ, SZ, ct.c_uint,
                              PR, PR, PR, SZ]
        self.gemm.restype = ct.c_int
        self.csr = self.library.n41_mod_csr_axis
        self.csr.argtypes = [ct.c_uint32, SZ, SZ, SZ, SZ, SZ, PU64,
                             PU32, PR, PR, PR, SZ]
        self.csr.restype = ct.c_int
        self.cap = cap
        self.writer = csv.writer(sys.stdout, lineterminator="\n")
        self.failed = False

    def check(self, condition, description):
        if not condition:
            self.failed = True
            print("FAIL " + description, file=sys.stderr)

    def emit(self, kind, fixture, p, flags, batch, row, col, re, im, status):
        ta = int(bool(flags & 1))
        ca = int(bool(flags & 4))
        tb = int(bool(flags & 2))
        cb = int(bool(flags & 8))
        self.writer.writerow((kind, fixture, p, ta, ca, tb, cb,
                              batch, row, col, re, im, status))

    def valid_gemm(self, p, fixture, flags, m, n, k, a, b):
        aa = residue_array(matrix_flat(a), p)
        bb = residue_array(matrix_flat(b), p)
        out = (Residue * (m * n))()
        status = self.gemm(p, m, n, k, flags, aa, bb, out, self.cap)
        self.check(status == 0, f"{fixture} p={p} flags={flags} ABI status {status}")
        if status != 0:
            self.emit("gemm", fixture, p, flags, -1, -1, -1, 0, 0, status)
            return None
        values = raw_pairs(out)
        for row in range(m):
            for col in range(n):
                re, im = values[row * n + col]
                self.check(re < p and im < p, "GEMM noncanonical output")
                self.emit("gemm", fixture, p, flags, 0, row, col, re, im, status)
        return values

    def valid_csr(self, p, fixture, outer, source, target, inner, rows, tensor):
        row_ptr, column, value, nnz = csr_arrays(rows, p)
        inp = residue_array(tensor_flat(tensor), p)
        out = (Residue * (outer * target * inner))()
        status = self.csr(p, outer, source, target, inner, nnz, row_ptr,
                          column, value, inp, out, self.cap)
        self.check(status == 0, f"{fixture} p={p} ABI status {status}")
        if status != 0:
            self.emit("csr", fixture, p, 0, -1, -1, -1, 0, 0, status)
            return None
        values = raw_pairs(out)
        for batch in range(outer):
            for row in range(target):
                for col in range(inner):
                    re, im = values[(batch * target + row) * inner + col]
                    self.check(re < p and im < p, "CSR noncanonical output")
                    self.emit("csr", fixture, p, 0, batch, row, col, re, im, status)
        return values

    def valid_cases(self, p):
        hand_result = None
        for flags in range(16):
            result = self.valid_gemm(p, "dense_hand", flags, 2, 2, 2,
                                     HAND_A, HAND_B)
            if flags == 0:
                hand_result = result
                self.check(result == canonical(matrix_flat(HAND_AB), p),
                           f"hand product p={p}")
        m, n, k = 19, 23, 17
        tile_a = [[(3*i - 5*j - 7, i*j - 2) for j in range(k)]
                  for i in range(m)]
        tile_b = [[(2*i + 5*j + 1, i - 3*j) for j in range(n)]
                  for i in range(k)]
        for flags in range(16):
            # Transposed storage reverses the transpose flags; no input
            # conjugation is made. The flags must perform it on device.
            a = transpose(tile_a) if flags & 1 else tile_a
            b = transpose(tile_b) if flags & 2 else tile_b
            self.valid_gemm(p, "dense_tile", flags, m, n, k, a, b)

        result = self.valid_csr(p, "csr_hand3", 2, 3, 3, 2,
                                HAND_CSR, HAND_INPUT)
        self.check(result == canonical(tensor_flat(HAND_CSR_EXPECTED), p),
                   f"hand CSR p={p}")
        result = self.valid_csr(p, "csr_zero", 1, 3, 2, 2,
                                [[], []], HAND_INPUT[:1])
        self.check(result == [(0, 0)] * 4, f"zero CSR p={p}")

        rows = []
        for row in range(7):
            columns = (sorted({row % 9, (row + 2) % 9, (2 * row + 5) % 9})
                       if row != 3 else [])
            rows.append([(col, (3 * row - 2 * col + 1, row + col - 4))
                         for col in columns])
        tensor = [[[(2*b + 3*s - 5*l + 1, b*s + 2*l - 7)
                    for l in range(19)] for s in range(9)]
                  for b in range(3)]
        self.valid_csr(p, "csr_tile", 3, 9, 7, 19, rows, tensor)
        return hand_result

    def crt_case(self, results):
        p_product = PRIMES[0] * PRIMES[1]
        if any(result is None for result in results):
            self.check(False, "missing CRT input")
            self.emit("crt", "crt_hand", p_product, 0, -1, -1, -1, 0, 0, 1)
            return
        for index in range(4):
            try:
                re = signed_crt([result[index][0] for result in results],
                                PRIMES, CRT_BOUND)
                im = signed_crt([result[index][1] for result in results],
                                PRIMES, CRT_BOUND)
            except ValueError as error:
                self.check(False, f"CRT {index}: {error}")
                self.emit("crt", "crt_hand", p_product, 0, 0,
                          index // 2, index % 2, 0, 0, 1)
                continue
            self.check((re, im) == HAND_AB[index // 2][index % 2],
                       "signed CRT result")
            self.emit("crt", "crt_hand", p_product, 0, 0,
                      index // 2, index % 2, re, im, 0)

    def invalid(self, fixture, p, status):
        self.emit("invalid", fixture, p, 0, -1, -1, -1, 0, 0, status)
        self.check(status == 2, f"{fixture}: expected rejection 2, got {status}")

    def invalid_cases(self):
        p = 101
        a = residue_array([(1, 0)], p)
        b = residue_array([(2, 0)], p)
        out = (Residue * 12)()
        self.invalid("gemm_bad_prime", 15,
                     self.gemm(15, 1, 1, 1, 0, a, b, out, self.cap))
        self.invalid("gemm_bad_flags", p,
                     self.gemm(p, 1, 1, 1, 16, a, b, out, self.cap))
        bad_a = (Residue * 1)(Residue(p, 0))
        self.invalid("gemm_bad_residue", p,
                     self.gemm(p, 1, 1, 1, 0, bad_a, b, out, self.cap))
        self.invalid("gemm_small_cap", p,
                     self.gemm(p, 1, 1, 1, 0, a, b, out, 1))
        size_max = SZ(-1).value
        self.invalid("gemm_size_overflow", p,
                     self.gemm(p, size_max, 2, 2, 0, a, b, out, self.cap))
        self.invalid("gemm_null_output", p,
                     self.gemm(p, 1, 1, 1, 0, a, b, None, self.cap))

        row_ptr, column, value, nnz = csr_arrays(HAND_CSR, p)
        inp = residue_array(tensor_flat(HAND_INPUT), p)
        bad_end = (ct.c_uint64 * 4)(0, 2, 4, 3)
        self.invalid("csr_bad_row_end", p,
                     self.csr(p, 2, 3, 3, 2, nnz, bad_end, column, value,
                              inp, out, self.cap))
        bad_order = (ct.c_uint64 * 4)(0, 3, 2, 4)
        self.invalid("csr_bad_row_order", p,
                     self.csr(p, 2, 3, 3, 2, nnz, bad_order, column, value,
                              inp, out, self.cap))
        bad_column = (ct.c_uint32 * nnz)(3, 1, 1, 2)
        self.invalid("csr_bad_column", p,
                     self.csr(p, 2, 3, 3, 2, nnz, row_ptr, bad_column, value,
                              inp, out, self.cap))
        bad_value = (Residue * nnz)(Residue(p, 0), Residue(0, 99),
                                     Residue(3, 1), Residue(4, 0))
        self.invalid("csr_bad_residue", p,
                     self.csr(p, 2, 3, 3, 2, nnz, row_ptr, column, bad_value,
                              inp, out, self.cap))
        self.invalid("csr_small_cap", p,
                     self.csr(p, 2, 3, 3, 2, nnz, row_ptr, column, value,
                              inp, out, 1))
        self.invalid("csr_zero_axis", p,
                     self.csr(p, 2, 0, 3, 2, nnz, row_ptr, column, value,
                              inp, out, self.cap))
        status = 0
        try:
            signed_crt([22], [p], CRT_BOUND)
        except ValueError:
            status = 2
        self.invalid("crt_insufficient", p, status)

    def run(self):
        self.writer.writerow(FIELDS)
        results = [self.valid_cases(p) for p in PRIMES]
        self.crt_case(results)
        self.invalid_cases()
        print("# END")
        return int(self.failed)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", help="compiled modular_contract shared library")
    parser.add_argument("--device-byte-cap", type=int, default=DEVICE_CAP)
    args = parser.parse_args()
    if not 0 < args.device_byte_cap <= DEVICE_CAP:
        parser.error("device cap must be between 1 and 512 MiB inclusive")
    # The registered run uses exactly DEVICE_CAP. Smaller caps are for
    # subsequent explicitly registered negative exercises only.
    return Validation(args.library, args.device_byte_cap).run()


if __name__ == "__main__":
    raise SystemExit(main())
