"""Direct exact Gaussian-integer controls for the modular CUDA ABI.

Gaussian integers are represented by a pair of arbitrary-precision Python
integers. All contractions are performed without modular reduction; reductions
and signed CRT are separate checks. No primary harness or kernel is imported.
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

Gaussian = tuple[int, int]
Matrix = list[list[Gaussian]]
PRIMES = (101, 2147483647)
ZERO: Gaussian = (0, 0)
ZERO_FLAGS = (0, 0, 0, 0)


def add(a: Gaussian, b: Gaussian) -> Gaussian:
    return a[0] + b[0], a[1] + b[1]


def multiply(a: Gaussian, b: Gaussian) -> Gaussian:
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def conjugate(a: Gaussian) -> Gaussian:
    return a[0], -a[1]


def transpose(matrix: Matrix) -> Matrix:
    return [list(column) for column in zip(*matrix, strict=True)]


def operate(matrix: Matrix, trans: int, conj: int) -> Matrix:
    result = transpose(matrix) if trans else matrix
    if conj:
        result = [[conjugate(entry) for entry in row] for row in result]
    return result


def direct_product(left: Matrix, right: Matrix) -> Matrix:
    """Exact row-column contraction, no reductions inside the sum."""
    assert len(left[0]) == len(right)
    assert all(len(row) == len(left[0]) for row in left)
    assert all(len(row) == len(right[0]) for row in right)
    result = []
    for row in left:
        output = []
        for col in range(len(right[0])):
            total = ZERO
            for axis, entry in enumerate(row):
                total = add(total, multiply(entry, right[axis][col]))
            output.append(total)
        result.append(output)
    return result


def primality_by_division(p: int) -> bool:
    if p < 2:
        return False
    if p % 2 == 0:
        return p == 2
    return all(p % divisor != 0 for divisor in range(3, math.isqrt(p) + 1, 2))


def signed_crt(residues: tuple[int, int], bound: int) -> int:
    """Two-prime signed lift, with a known bound and unique representative."""
    a, b = PRIMES
    modulus = a * b
    assert math.gcd(a, b) == 1 and modulus > 2 * bound
    x, y = residues
    assert 0 <= x < a and 0 <= y < b
    lift = x + a * ((y - x) * pow(a, -1, b) % b)
    if 2 * lift > modulus:
        lift -= modulus
    assert abs(lift) <= bound
    assert lift % a == x and lift % b == y
    return lift


def scalar_crt_check(value: int, bound: int) -> int:
    residues = value % PRIMES[0], value % PRIMES[1]
    reconstructed = signed_crt(residues, bound)
    assert reconstructed == value
    return reconstructed


def square_operands() -> tuple[Matrix, Matrix]:
    left = [[(1, 2), (3, -1)], [(0, 1), (-2, 4)]]
    right = [[(2, -1), (-1, 0)], [(5, 3), (2, 2)]]
    return left, right


def edge_operands() -> tuple[Matrix, Matrix]:
    m, n, k = 19, 23, 17
    left = [[(3*i - 5*j - 7, i*j - 2) for j in range(k)] for i in range(m)]
    right = [[(2*i + 5*j + 1, i - 3*j) for j in range(n)] for i in range(k)]
    return left, right


def csr_map() -> Matrix:
    return [[(1, 0), (0, -2), (0, 0)], [(0, 0), (3, 1), (4, 0)]]


def csr_batches() -> list[Matrix]:
    return [
        [[(1, 1), (2, -1)], [(3, 0), (-1, 2)], [(4, -1), (-2, 0)]],
        [[(-3, 1), (0, 0)], [(2, 1), (5, 0)], [(1, -1), (-4, 2)]],
    ]


def csr_tile_map() -> Matrix:
    matrix = [[ZERO for _ in range(9)] for _ in range(7)]
    for row in range(7):
        if row == 3:
            continue
        columns = sorted({row % 9, (row + 2) % 9, (2*row + 5) % 9})
        for col in columns:
            matrix[row][col] = 3*row - 2*col + 1, row + col - 4
    return matrix


def csr_tile_batches() -> list[Matrix]:
    return [
        [[(2*b + 3*s - 5*l + 1, b*s + 2*l - 7) for l in range(19)]
         for s in range(9)]
        for b in range(3)
    ]


def exact_cases():
    for fixture, operands in (("dense_hand", square_operands()),
                              ("dense_tile", edge_operands())):
        for flag in range(16):
            ta = flag & 1
            tb = (flag >> 1) & 1
            ca = (flag >> 2) & 1
            cb = (flag >> 3) & 1
            left, right = operands
            if fixture == "dense_tile":
                left = transpose(left) if ta else left
                right = transpose(right) if tb else right
            product = direct_product(operate(left, ta, ca), operate(right, tb, cb))
            yield "gemm", fixture, (ta, ca, tb, cb), 0, product

    hand3 = csr_map() + [[ZERO] * 3]
    for batch, source in enumerate(csr_batches()):
        yield "csr", "csr_hand3", ZERO_FLAGS, batch, direct_product(hand3, source)

    zero_map = [[ZERO] * 3 for _ in range(2)]
    yield "csr", "csr_zero", ZERO_FLAGS, 0, direct_product(zero_map, csr_batches()[0])

    tile_map = csr_tile_map()
    for batch, source in enumerate(csr_tile_batches()):
        yield "csr", "csr_tile", ZERO_FLAGS, batch, direct_product(tile_map, source)


def verify_exact_examples() -> None:
    left, right = square_operands()
    assert direct_product(left, right) == [[(22, 7), (7, 2)], [(-21, 16), (-12, 3)]]
    expected = [
        [[(1, -5), (6, 1)], [(25, -1), (-13, 5)]],
        [[(-1, -3), (0, -10)], [(9, 1), (-1, 13)]],
    ]
    for source, reference in zip(csr_batches(), expected, strict=True):
        assert direct_product(csr_map(), source) == reference


def expected_invalid_cases() -> list[tuple[str, int]]:
    """ABI validation expectations, no calls to primary implementation."""
    return [
        ("gemm_bad_prime", 15),       # composite modulus
        ("gemm_bad_flags", 101),     # outside the four defined flag bits
        ("gemm_bad_residue", 101),   # component not in [0,p)
        ("gemm_small_cap", 101),     # buffers exceed supplied device-byte cap
        ("gemm_size_overflow", 101), # shape product/byte count overflows
        ("gemm_null_output", 101),   # nonempty output, null pointer
        ("csr_bad_row_end", 101),    # final row offset differs from nnz
        ("csr_bad_row_order", 101),  # decreasing row offsets
        ("csr_bad_column", 101),     # column outside source extent
        ("csr_bad_residue", 101),    # noncanonical residue
        ("csr_small_cap", 101),      # buffers exceed supplied device-byte cap
        ("csr_zero_axis", 101),      # zero axis extent, not an empty row
        ("crt_insufficient", 101),   # product <= twice the signed bound
    ]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    for p in PRIMES:
        assert primality_by_division(p)
        print(f"PRIME {p} PASS trial divisors through {math.isqrt(p)}")
    for composite in (1, 15, 91, 2147483646):
        assert not primality_by_division(composite)
        print(f"NONPRIME {composite} PASS rejected by trial division")
    verify_exact_examples()
    bound = 100_000_000_000
    modulus = math.prod(PRIMES)
    assert modulus > 2 * bound
    for real, imag in ((-bound, bound), (bound-1, -bound+1), (0, 0),
                       (-2147483648, 2147483648), (2147483647, -101), (-1, 1)):
        scalar_crt_check(real, bound)
        scalar_crt_check(imag, bound)
        print(f"CRT signed Gaussian integer ({real},{imag}) PASS")
    assert PRIMES[0] <= 2 * 64  # insufficient single-prime signed bound
    cases = list(exact_cases())
    count = 0
    max_component = 0
    with args.output.open("w", newline="", encoding="ascii") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("kind", "fixture", "p", "ta", "ca", "tb", "cb",
                         "batch", "row", "col", "re", "im", "status"))
        for p in PRIMES:
            for kind, fixture, flags, batch, matrix in cases:
                for row, values in enumerate(matrix):
                    for col, (real, imag) in enumerate(values):
                        max_component = max(max_component, abs(real), abs(imag))
                        scalar_crt_check(real, bound)
                        scalar_crt_check(imag, bound)
                        writer.writerow((kind, fixture, p, *flags, batch, row, col,
                                         real % p, imag % p, 0))
                        count += 1
        assert count == 14942
        left, right = square_operands()
        for row, values in enumerate(direct_product(left, right)):
            for col, (real, imag) in enumerate(values):
                writer.writerow(("crt", "crt_hand", modulus, *ZERO_FLAGS, 0,
                                 row, col, scalar_crt_check(real, 64),
                                 scalar_crt_check(imag, 64), 0))
        invalid_cases = expected_invalid_cases()
        assert len(invalid_cases) == 13
        for fixture, p in invalid_cases:
            writer.writerow(("invalid", fixture, p, *ZERO_FLAGS,
                             -1, -1, -1, 0, 0, 2))
        stream.write("# END\n")
    print(f"RESULT {count} residue pairs, 4 signed CRT rows, 13 expected rejections")
    print(f"EXACT max component {max_component}; signed CRT bound {bound}; modulus {modulus}")


if __name__ == "__main__":
    main()
