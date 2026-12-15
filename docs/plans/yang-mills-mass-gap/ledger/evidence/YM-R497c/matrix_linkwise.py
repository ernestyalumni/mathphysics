"""Recompute the local cutoff weights and complex-matrix force in R497c."""
from math import fsum, isfinite, sqrt
from pathlib import Path
from struct import Struct
import argparse

from matrix_reader import (
    EPS, FRAMES, ZERO, faces, force_from_four_links, free_links, matrix, window_haar,
)
from frechet_projectors import frechet


def compare(observed, expected):
    delta = abs(observed-expected)
    if not isfinite(delta) or delta > EPS:
        raise ArithmeticError((observed, expected, delta))
    return delta


def audit_rows(path, cell, replica, active):
    global_rows = {}
    link_rows = {f: {} for f in FRAMES}
    for line in path.read_text().splitlines():
        kind, c, r, f, *values = line.split()
        frame = int(f)
        if (int(c), int(r)) != (cell, replica) or frame not in link_rows:
            raise ValueError("invalid audit identity")
        if kind == "AUDIT" and len(values) == 4 and frame not in global_rows:
            global_rows[frame] = tuple(map(float, values))
        elif kind == "DIR" and len(values) == 10:
            idx = int(values[0])
            if idx in link_rows[frame]:
                raise ValueError("duplicate link")
            link_rows[frame][idx] = tuple(map(float, values[1:]))
        else:
            raise ValueError("unexpected audit fields")
    if set(global_rows) != set(FRAMES) or any(set(row) != active for row in link_rows.values()):
        raise ValueError("incomplete frame or direction set")
    return global_rows, link_rows


def frame_audit(raw, geometry, root_beta, directions, expected):
    tangents = [ZERO] * len(raw)
    haar_parts, div_parts, cutoff_parts = [], [], []
    delta = 0.0
    for idx, row in directions.items():
        chi_old, fx, fy, fz, vx, vy, vz, divergence, cutoff_old = row
        uncut = (fx, fy, fz)
        chi, cutoff, _ = window_haar(raw[idx], uncut, root_beta)
        clipped = tuple(chi*v for v in uncut)
        _, _, haar = window_haar(raw[idx], clipped, root_beta)
        tangents[idx] = frechet(raw[idx], clipped) if chi else ZERO
        delta = max(delta, compare(chi, chi_old), compare(cutoff, cutoff_old),
                    *(compare(a, b) for a, b in zip(clipped, (vx, vy, vz))))
        haar_parts.append(haar)
        div_parts.append(chi*divergence)
        cutoff_parts.append(cutoff)
    force = force_from_four_links(geometry, [matrix(q) for q in raw], tangents, root_beta)
    observed = force, fsum(haar_parts), fsum(div_parts), fsum(cutoff_parts)
    return observed, max(delta, *(compare(a, b) for a, b in zip(observed, expected)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("audit", type=Path)
    args = parser.parse_args()
    with args.raw.open("rb") as raw:
        tag, cell, d, beta, replica, _, _, count, _ = raw.readline().split()
        d, beta, cell, replica = int(d), float(beta), int(cell), int(replica)
        if tag != b"R491" or int(count) != 1024 or d not in (2, 4):
            raise ValueError("incompatible stream")
        q_list = Struct("<" + "dddd"*(d*4**d))
        offset = raw.tell()
        if args.raw.stat().st_size != offset + int(count)*q_list.size:
            raise ValueError("wrong binary payload size")
        geometry = faces(d)
        checks, directions = audit_rows(args.audit, cell, replica, free_links(d))
        for frame in FRAMES:
            raw.seek(offset+frame*q_list.size)
            q_data = q_list.unpack(raw.read(q_list.size))
            q = tuple(zip(*(iter(q_data),)*4))
            observed, delta = frame_audit(q, geometry, sqrt(beta), directions[frame], checks[frame])
            columns = tuple(format(x, ".17g") for x in (*observed, delta))
            print("MATRIX", cell, replica, frame, *columns)


if __name__ == "__main__":
    main()
