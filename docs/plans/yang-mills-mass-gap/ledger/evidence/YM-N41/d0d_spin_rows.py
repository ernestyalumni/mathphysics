"""Independent spin-tensor evaluator for the sealed D0d 99-row table.

The input points are fixed by the independent rank selector. This reader
does not use the Cartesian moment evaluator, interpolation matrix, or
an interpolation result. It uses the already verified physical D0c
spin tensor at the identical coefficient grid.
"""
import csv
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import sys

from common_frame_three_rim_physical import (
    bessel_grid, install_coefficients, engine, REGIME, ERROR,
)


POINTS_SHA256 = "21df3f3090b429c8ad83efe59d043f1bdcd02734b3397be9ff1184d22484e96c"
HEADER = ("row_id", "grid_index", "s", "u", "v", "w", "z", "h",
          *(f"x{rim}_{i}" for rim in ("12", "13", "23") for i in range(4)))
BATCHES = ((0, 33), (33, 66), (66, 99))


def read_points(path):
    if sha256(path.read_bytes()).hexdigest() != POINTS_SHA256:
        raise ValueError("unregistered rank-selector points file")
    with path.open(newline="") as fp:
        reader = csv.DictReader(fp)
        if tuple(reader.fieldnames) != HEADER:
            raise ValueError("unexpected rank-selector schema")
        rows = []
        for index, record in enumerate(reader):
            if int(record["row_id"]) != index:
                raise ValueError("rank-selector row IDs not consecutive")
            qs = []
            for rim in ("12", "13", "23"):
                q = tuple(F(record[f"x{rim}_{i}"]) for i in range(4))
                if sum(v*v for v in q) != 1:
                    raise ValueError(f"nonunit quaternion row {index}, rim {rim}")
                qs.append(q)
            rows.append(tuple(qs))
    if len(rows) != 99:
        raise ValueError("expected all 99 locked rank rows")
    return rows


def run(points_path, start, stop, fp):
    if (start, stop) not in BATCHES:
        raise ValueError("unregistered D0d batch range")
    rows = read_points(points_path)
    table = bessel_grid()
    if ERROR >= F(1, 10**12):
        raise ValueError("unexpected raw coefficient error")
    install_coefficients(table)
    writer = csv.writer(fp, lineterminator="\n")
    writer.writerow(("row_id", "moment", "numerator", "denominator"))
    for row_id in range(start, stop):
        values = engine.compute_row(rows[row_id], REGIME)
        if values["M"]-ERROR <= F(1, 8):
            raise ValueError(f"nonpositive or small mean row {row_id}")
        for moment in engine.MOMENTS:
            value = values[moment]
            writer.writerow((row_id, moment, value.numerator, value.denominator))
        fp.flush()
    print(f"sealed input {POINTS_SHA256}; exact batch [{start},{stop}), "
          f"{(stop-start)*6} moment fields, all quaternion and mean controls pass")


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit("usage: d0d_spin_rows.py POINTS_CSV START STOP OUTPUT_CSV")
    with open(sys.argv[4], "x", newline="") as fp:
        run(Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), fp)
