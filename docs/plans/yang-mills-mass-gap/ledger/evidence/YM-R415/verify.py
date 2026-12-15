"""Compare exact SU(2) Haar projector entries and reject an orientation mutant."""
import csv
from pathlib import Path
import sys


def matrix_file(path):
    with Path(path).open(newline="", encoding="ascii") as stream:
        rows = [tuple(map(int, row)) for row in csv.reader(stream)]
    dims = (64, 64, 32)
    keys = [(mode, i, j) for mode, n in enumerate(dims) for i in range(n) for j in range(n)]
    if len(rows) != len(keys):
        raise ValueError("projector row count mismatch")
    matrices = [[[0] * n for _ in range(n)] for n in dims]
    for key, row in zip(keys, rows, strict=True):
        if len(row) != 5 or row[:3] != key or row[4] != 0:
            raise ValueError(f"invalid key or imaginary entry at {key}")
        mode, i, j = key
        matrices[mode][i][j] = row[3]
    return matrices


def verify_projectors(projectors):
    for mode, matrix in enumerate(projectors):
        n = len(matrix)
        if sum(matrix[i][i] for i in range(n)) != (5 * 192 if mode < 2 else 0):
            raise ValueError(f"wrong trace in mode {mode}")
        for i in range(n):
            for j in range(n):
                if matrix[i][j] != matrix[j][i]:
                    raise ValueError(f"projector not Hermitian in mode {mode}")
                product = sum(matrix[i][k] * matrix[k][j] for k in range(n))
                if product != 192 * matrix[i][j]:
                    raise ValueError(f"projector not idempotent in mode {mode}")
                if mode == 2 and matrix[i][j] != 0:
                    raise ValueError("odd center parity projector must vanish")


def main():
    if len(sys.argv) != 5:
        raise SystemExit("usage: verify.py PAIRINGS.csv DESKTOP.csv LAPTOP.csv MUTANT.csv")
    reference, desktop, laptop, mutant = map(matrix_file, sys.argv[1:])
    verify_projectors(reference)
    verify_projectors(desktop)
    verify_projectors(laptop)
    if reference != desktop or reference != laptop:
        raise ValueError("device entries differ from the independent pairing oracle")
    if Path(sys.argv[2]).read_bytes() != Path(sys.argv[3]).read_bytes():
        raise ValueError("device transcripts are not byte-identical")
    if mutant[0] != reference[0] or mutant[2] != reference[2] or mutant[1] == reference[1]:
        raise ValueError("orientation mutant did not alter exactly the mixed projector")
    changed = sum(a != b for row_a, row_b in zip(mutant[1], reference[1])
                  for a, b in zip(row_a, row_b))
    print("PASS 9216 exact entries per device, two rank-five projectors, odd projector zero")
    print(f"REJECT orientation mutation: {changed} entries changed")


if __name__ == "__main__":
    main()
