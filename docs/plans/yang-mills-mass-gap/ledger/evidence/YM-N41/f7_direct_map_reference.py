#!/usr/bin/env python3
"""Independent F7 cap-one reference by direct original-entry products."""

import csv
import hashlib
import json
import math
import sys
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from pathlib import Path

from f4_independent_total_color import (
    ONE, TOTAL_HEADER, fourier_keys, map_tables, mean_to_fourier,
    pair_to_fourier, scale,
)

HEADER = (
    *("l_" + key for key in TOTAL_HEADER),
    *("r_" + key for key in TOTAL_HEADER),
    "j1", "j2", "j3", "R1", "R2", "R3", "num", "den",
)
ODD_LEFT = (1, 1, 0, 2, 2, 0, 2, 2, 1)
ODD_RIGHT = (0, 0, 1, 0, 0, 2, 0, 2, 1)
ODD_TARGET = (1, 1, 1, 2, 2, 2)
FOURIER = fourier_keys()


def require(condition, description):
    if not condition:
        raise ValueError(description)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def real_image(table):
    result = {}
    for key, (re, im) in table.items():
        require(key in FOURIER and im == 0, "unexpected or nonreal invariant image")
        if re:
            result[key] = re
    return result


@cache
def raw_product(left, right):
    """Fuse one explicit pair of original spin matrix-entry triples.

    The old F4 direct extraction uses closed binomial E0 columns and
    their weighted duals, then the target singlet column, without the
    F7 factorization into reduced local product scalars and a network.
    """
    return real_image(pair_to_fourier({(left, right): ONE}))


def add_scaled(result, terms, scalar):
    for key, coefficient in terms.items():
        result[key] += scalar * coefficient


def expanded_product(left, right, inverse):
    out = defaultdict(F)
    for l_raw, l_coefficient in inverse[left].items():
        for r_raw, r_coefficient in inverse[right].items():
            add_scaled(out, raw_product(l_raw, r_raw), l_coefficient * r_coefficient)
    return {key: value for key, value in out.items() if value}


def all_magnetic_product(left, right, inverse):
    """Separate coefficient-dual magnetic lift for the dimension control."""
    R = left[-2]
    out = defaultdict(F)
    for A in range(R+1):
        coefficient = F(
            (-1 if (A-R//2) % 2 else 1) * math.comb(R, R//2),
            math.comb(R, A),
        )
        image = expanded_product((*left[:-1], A), (*right[:-1], R-A), inverse)
        add_scaled(out, image, coefficient)
    return {key: value for key, value in out.items() if value}


def verify_linear(keys, inverse):
    for key in keys:
        image = real_image(mean_to_fourier({
            raw: scale(ONE, coefficient) for raw, coefficient in inverse[key].items()
        }))
        require(image == {key[:6]: F(1)}, "linear invariant normalization")
    return len(keys)


def run(output):
    output.mkdir()
    forward, inverse, totals = map_tables()
    require(len(forward) == len(inverse) == 125, "raw/total basis dimensions")
    require(sum(map(len, forward.values())) == sum(map(len, inverse.values())) == 691,
            "previously sealed sparse map supports")
    groups = {
        R: tuple(key for key in totals if key[-2:] == (R, R//2))
        for R in (0, 2, 4, 6)
    }
    require(tuple(map(len, groups.values())) == (15, 21, 8, 1), "center multiplicities")
    require(len(FOURIER) == len(set(FOURIER)) == 99, "target dimension")
    linear_count = verify_linear(groups[0], inverse)

    # Check the independently summed full magnetic ratio against the
    # directly projected weighted center image for the registered odd pair.
    unweighted = expanded_product(ODD_LEFT, ODD_RIGHT, inverse)
    R = ODD_LEFT[-2]
    weighted = {key: (R+1)*value for key, value in unweighted.items()}
    full = all_magnetic_product(ODD_LEFT, ODD_RIGHT, inverse)
    require(ODD_TARGET in weighted and weighted[ODD_TARGET] != 0,
            "registered odd-orientation coefficient missing")
    require(full == weighted, "full magnetic lift differs from weighted center")
    require(full != unweighted, "dimension-factor mutation undetected")

    count = 0
    nonempty = 0
    supports = 0
    images = {}
    path = output / "pair-to-fourier.csv"
    with path.open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(HEADER)
        for R, group in groups.items():
            for left in group:
                for right in group:
                    # Compute ordered pairs separately, rather than use
                    # symmetry to skip any logical input columns.
                    central = expanded_product(left, right, inverse)
                    image = {key: (R+1)*value for key, value in central.items()}
                    images[left, right] = image
                    if (right, left) in images:
                        require(image == images[right, left], "ordered pair symmetry")
                    for key, coefficient in sorted(image.items()):
                        writer.writerow((*left, *right, *key,
                                         coefficient.numerator, coefficient.denominator))
                    count += 1
                    nonempty += bool(image)
                    supports += len(image)
            print(f"R={R}: {len(group)**2} exact ordered image columns", flush=True)
    require(count == 731 and len(images) == count, "logical pair coverage")
    require(images[ODD_LEFT, ODD_RIGHT] == full, "registered odd pair output mismatch")
    manifest = {
        "cap": 1,
        "center_keys": sum(map(len, groups.values())),
        "logical_pair_keys": count,
        "logical_fourier_keys": len(FOURIER),
        "logical_entries": count * len(FOURIER),
        "nonempty_pair_keys": nonempty,
        "sparse_map_count": supports,
        "linear_invariant_controls": linear_count,
        "complete_map_compositions": 250,
        "odd_orientation_coefficient": str(full[ODD_TARGET]),
        "dimension_factor_mutation_detected": True,
        "full_magnetic_control": True,
        "raw_pair_product_cache": raw_product.cache_info()._asdict(),
        "pair_to_fourier_sha256": sha(path),
    }
    with (output / "manifest.json").open("x") as stream:
        json.dump(manifest, stream, sort_keys=True, indent=2)
        stream.write("\n")
    print(json.dumps(manifest, sort_keys=True), flush=True)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: f7_direct_map_reference.py NEW_MAP_DIRECTORY")
    run(Path(sys.argv[1]))
