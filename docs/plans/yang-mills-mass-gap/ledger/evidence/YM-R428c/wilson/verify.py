"""Compare exact directed output. Exercise three red flags independently."""
from pathlib import Path
import sys


def check(lines, expected):
    a = sorted([s.split() for s in lines])
    b = sorted([s.split() for s in expected])
    if len(a) != 40 or len({tuple(row[:3]) for row in a if row[0] == "row"}) != 30:
        raise ValueError("grid incomplete")
    if len(b) != len(a):
        raise ValueError("length mismatch")
    for x, y in zip(a, b):
        if x != y:
            raise ValueError(("disagree", x, y))


root = Path(sys.argv[1])
mine = (root/"producer.txt").read_text().splitlines()
other = (root/"independent.txt").read_text().splitlines()
check(mine, other)
print("30 rows, 2 geometries and 8 endpoints match")
for what, prefix, col in [("missing winding", "geom 2 ", 3),
                          ("multiplicity", "geom 4 ", 2),
                          ("cost", "row 4 500 ", 14)]:
    data = mine.copy()
    i, = [k for k, s in enumerate(data) if s.startswith(prefix)]
    row = data[i].split()
    row[col] = str(int(row[col])-1)
    data[i] = " ".join(row)
    try:
        check(data, other)
    except ValueError:
        print("rejected", what)
    else:
        raise AssertionError(what)
