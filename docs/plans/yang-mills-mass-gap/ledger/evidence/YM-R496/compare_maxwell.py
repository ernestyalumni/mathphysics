"""Compare all registered Maxwell path-average Fourier rows."""

from argparse import ArgumentParser
from math import isfinite
from pathlib import Path


def read(path, sizes):
    values = {}
    for row in Path(path).read_text().splitlines():
        tag, length, n, line, average = row.split()
        length, n = int(length), int(n)
        line, average = float(line), float(average)
        assert tag == "VAR" and n == 4 * length and length not in values
        assert isfinite(line) and line >= length / 4 - 2e-8
        assert isfinite(average) and -2e-8 <= average <= 2 + 2e-8
        values[length] = (line, average)
    assert set(values) == sizes
    return values


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--stretch", action="store_true")
    parser.add_argument("readers", nargs=3)
    args = parser.parse_args()
    sizes = {64} if args.stretch else {2, 4, 8, 16, 32}
    readers = [read(path, sizes) for path in args.readers]
    maximum = 0.0
    for length in sorted(sizes):
        spread = max(max(v) - min(v) for v in zip(*(rows[length] for rows in readers)))
        assert spread <= 2e-8, (length, spread)
        maximum = max(maximum, spread)
        print(length, *readers[-1][length], spread)
    print("max_error", maximum)


if __name__ == "__main__":
    main()
