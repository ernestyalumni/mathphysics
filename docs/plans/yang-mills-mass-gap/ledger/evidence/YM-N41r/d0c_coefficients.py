"""Third coefficient check using the previously frozen local-model-assisted recurrence."""
from fractions import Fraction
from qwen_bounds import alpha
import csv
import sys

GRID = 10**20
X = Fraction(11949, 10000)
DELTA = Fraction(2, GRID)

with open(sys.argv[1], "x", newline="") as stream:
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(["n", "lower", "upper", "rounded"])
    for n in range(9):
        lo, hi = alpha(n, X, 48) if n else (Fraction(1), Fraction(1))
        scaled = lo * GRID
        approx = Fraction(scaled.numerator // scaled.denominator, GRID)
        assert hi - lo < Fraction(1, GRID)
        assert approx <= lo <= hi <= approx + DELTA
        writer.writerow([n, lo, hi, approx])
