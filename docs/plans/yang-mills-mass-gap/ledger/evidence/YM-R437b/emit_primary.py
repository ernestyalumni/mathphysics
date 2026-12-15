#!/usr/bin/env python3
"""Emit the fixed original-coordinate input for the R437b CUDA reader."""

import argparse
import importlib.util
from math import isqrt
from pathlib import Path
import struct


MAGIC = b"YR437BP1"
DIMENSION = 8192
SECTORS = 8


def load_patch_geometry():
    source = Path(__file__).resolve().parents[1] / "YM-R437" / "patch.py"
    spec = importlib.util.spec_from_file_location("ym_r437_patch", source)
    if spec is None or spec.loader is None:
        raise ImportError(f"could not load frozen R437 geometry from {source}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def sector_input(patch, geometry, sector, chart, marked_coordinate):
    grid = patch.sector_grid(geometry, sector, patch.CUBE_PATCH_LINKS, chart, marked_coordinate)
    left_roots, right_roots, patterns = [], [], []
    states = geometry.sector_states(sector)
    for point in grid.pair_coordinates:
        if states[point] & 1:
            raise ValueError(f"sector {sector}: representative still has the pivot link")
        partner = point ^ marked_coordinate
        left = isqrt(grid.weights[point])
        right = isqrt(grid.weights[partner])
        if left * left != grid.weights[point] or right * right != grid.weights[partner]:
            raise ValueError(f"sector {sector}: nonintegral square root of electric weight")
        left_roots.append(left)
        right_roots.append(right)
        patterns.append(grid.patterns[point])
    return left_roots, right_roots, patterns


def emit(path):
    patch = load_patch_geometry()
    r435 = patch.R435
    cube = next(spec for spec in r435.GEOMETRIES if spec["name"] == "cube")
    geometry = r435.Geometry(cube, "plaquette").validate()
    links = tuple(link for link in range(geometry.n_links) if geometry.marked & (1 << link))
    if links != patch.CUBE_PATCH_LINKS or links[0] != 0:
        raise ValueError("wrong indexed xy patch or pivot")
    marked_coordinate = geometry.coordinate(geometry.marked)
    chart = patch.quotient_chart(geometry, 1, marked_coordinate)
    if len(chart) != DIMENSION or tuple(r435.SECTORS) != tuple(range(SECTORS)):
        raise ValueError("wrong quotient dimension or sector order")
    magnetic = r435.magnetic_coefficients(geometry, "interacting")
    magnetic_rows = (
        [magnetic[point] for point in chart],
        [magnetic[point ^ marked_coordinate] for point in chart],
    )
    if sum(map(sum, magnetic_rows)) != 4 ** 24:
        raise ValueError("wrong spatial Wilson scale")
    with path.open("xb") as stream:
        stream.write(struct.pack("<8sII", MAGIC, DIMENSION, SECTORS))
        for row in magnetic_rows:
            stream.write(struct.pack(f"<{DIMENSION}Q", *row))
        for sector in r435.SECTORS:
            for row in sector_input(patch, geometry, sector, chart, marked_coordinate):
                stream.write(struct.pack(f"<{DIMENSION}I", *row))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new binary output path")
    args = parser.parse_args()
    emit(args.output)


if __name__ == "__main__":
    main()
