"""Validate and summarize the byte-identical R508 output schema."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import argparse
import re


def inspect(left, right):
    source = left.read_bytes()
    if source != right.read_bytes():
        raise ValueError("R508 quaternion and matrix rows differ")
    expected = list(product(range(2), range(5), ("dense", "hinge")))
    lines = source.decode("ascii").splitlines()
    if len(lines) != len(expected):
        raise ValueError("incorrect R508 case count")
    total = 0
    flat = {}
    pure_mutant = [0, 0]
    hinge = {3: F(116, 842), 4: F(68, 290) * F(528, 530)}
    for line, key in zip(lines, expected):
        tag, sh, fr, name, *values = line.split()
        shape, frame = int(sh), int(fr)
        if tag != "CASE" or (shape, frame, name) != key or len(values) != 10:
            raise ValueError(f"incorrect case schema {key}")
        faces, copies, curved, seam, failures = map(int, values[:5])
        if faces != (1536, 2304)[shape] or 4*copies != faces:
            raise ValueError(f"incorrect face counts {key}")
        if curved != (0, 0, 0, 24, 44)[frame] or (frame >= 3 and seam < 1):
            raise ValueError(f"incorrect curvature placement {key}")
        if frame in (1, 2):
            pure_mutant[shape] = max(pure_mutant[shape], failures)
        hessian, curve_norm, weighted, curvature = map(F, values[5:9])
        if hessian != weighted+curvature or not re.fullmatch("[0-9a-f]{64}", values[9]):
            raise ValueError(f"incorrect Hessian sum or face digest {key}")
        if frame == 0:
            flat[shape, name] = hessian
        if frame < 3 and not (hessian == curve_norm == weighted == flat[shape, name] and curvature == 0):
            raise ValueError(f"incorrect flat gauge control {key}")
        if name == "hinge":
            if curvature != hinge.get(frame, 0):
                raise ValueError(f"incorrect seam hinge correction {key}")
            if frame >= 3:
                print("HINGE", shape, frame, "HESSIAN", hessian,
                      "WEIGHTED", weighted, "CURVATURE", curvature)
        total += faces
    if min(pure_mutant) <= 0:
        raise ValueError("periodic seam mutant survived both pure-gauge frames")
    print("CASES", len(lines), "FACES", total)
    print("PURE_GAUGE_SEAM_MUTANT_WITNESSES", *pure_mutant)
    print("R508 PRIMARY AND MATRIX MATCH")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("quaternion", type=Path)
    parser.add_argument("matrix", type=Path)
    args = parser.parse_args()
    inspect(args.quaternion, args.matrix)
