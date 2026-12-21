"""Arithmetic-only replay with the local-model-authored exact dot product."""
import csv
import sys

from qwen_dot import dot_gaussian

PRIMES = (101, 2147483647)
A = [[(1, 2), (3, -1)], [(0, 1), (-2, 4)]]
B = [[(2, -1), (-1, 0)], [(5, 3), (2, 2)]]
COLUMNS = ("kind", "fixture", "p", "ta", "ca", "tb", "cb",
           "batch", "row", "col", "re", "im", "status")


def transpose(matrix):
    return [list(col) for col in zip(*matrix)]


def conjugate(matrix):
    return [[(real, -imag) for real, imag in row] for row in matrix]


def write_gemm(writer, fixture, p, stored_a, stored_b, flags):
    ta, tb, ca, cb = (int(bool(flags & mask)) for mask in (1, 2, 4, 8))
    matrix_a = transpose(stored_a) if ta else stored_a
    matrix_b = transpose(stored_b) if tb else stored_b
    if ca:
        matrix_a = conjugate(matrix_a)
    if cb:
        matrix_b = conjugate(matrix_b)
    for row, left in enumerate(matrix_a):
        for col, right in enumerate(transpose(matrix_b)):
            real, imag = dot_gaussian(zip(left, right), p)
            writer.writerow(("gemm", fixture, p, ta, ca, tb, cb,
                             0, row, col, real, imag, 0))


def write_csr(writer, fixture, p, rows, batches):
    for batch, x in enumerate(batches):
        for row, entries in enumerate(rows):
            for col in range(len(x[0])):
                pairs = [(value, x[source][col]) for source, value in entries]
                real, imag = dot_gaussian(pairs, p)
                writer.writerow(("csr", fixture, p, 0, 0, 0, 0,
                                 batch, row, col, real, imag, 0))


def main(path):
    matrix_a = [[(3*i-5*j-7, i*j-2) for j in range(17)] for i in range(19)]
    matrix_b = [[(2*i+5*j+1, i-3*j) for j in range(23)] for i in range(17)]
    hand_rows = [[(0, (1, 0)), (1, (0, -2))],
                 [(1, (3, 1)), (2, (4, 0))], []]
    hand_x = [[[(1, 1), (2, -1)], [(3, 0), (-1, 2)], [(4, -1), (-2, 0)]],
              [[(-3, 1), (0, 0)], [(2, 1), (5, 0)], [(1, -1), (-4, 2)]]]
    tile_rows = []
    for r in range(7):
        cols = [] if r == 3 else sorted({r % 9, (r+2) % 9, (2*r+5) % 9})
        tile_rows.append([(c, (3*r-2*c+1, r+c-4)) for c in cols])
    tile_x = [[[(2*b+3*s-5*l+1, b*s+2*l-7) for l in range(19)]
               for s in range(9)] for b in range(3)]
    with open(path, "x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(COLUMNS)
        for p in PRIMES:
            for flags in range(16):
                write_gemm(writer, "dense_hand", p, A, B, flags)
            for flags in range(16):
                sa = transpose(matrix_a) if flags & 1 else matrix_a
                sb = transpose(matrix_b) if flags & 2 else matrix_b
                write_gemm(writer, "dense_tile", p, sa, sb, flags)
            write_csr(writer, "csr_hand3", p, hand_rows, hand_x)
            write_csr(writer, "csr_zero", p, [[], []], [[[(0, 0)]*2]*3])
            write_csr(writer, "csr_tile", p, tile_rows, tile_x)
        modulus = PRIMES[0]*PRIMES[1]
        for row, left in enumerate(A):
            for col, right in enumerate(transpose(B)):
                residue = dot_gaussian(zip(left, right), modulus)
                real, imag = (r if 2*r <= modulus else r-modulus for r in residue)
                assert max(abs(real), abs(imag)) <= 64
                writer.writerow(("crt", "crt_hand", modulus, 0, 0, 0, 0,
                                 0, row, col, real, imag, 0))
        stream.write("# END\n")


if __name__ == "__main__":
    main(sys.argv[1])
