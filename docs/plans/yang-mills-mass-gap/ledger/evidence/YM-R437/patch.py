#!/usr/bin/env python3
"""Exact period-two gauge patch density and grouped repeated trace for YM-R437."""

import argparse
import importlib.util
from collections import Counter
from fractions import Fraction
from math import isqrt, lcm
from pathlib import Path
from typing import NamedTuple


def load_r435():
    path = Path(__file__).resolve().parents[1] / "YM-R435" / "integer_opus.py"
    spec = importlib.util.spec_from_file_location("ym_r435_integer", path)
    if spec is None or spec.loader is None:
        raise ImportError(f"could not load the R435 integer routines from {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


R435 = load_r435()
require = R435.require
CUBE_PATCH_LINKS = (0, 1, 4, 6)
PATTERN_COUNT = 16
COMPLEMENT = PATTERN_COUNT - 1
REPRESENTATIVE_PATTERNS = tuple(range(0, PATTERN_COUNT, 2))
TILT_SCALE = 16


class SectorGrid(NamedTuple):
    patterns: list
    weights: list
    empty_weights: list
    pair_roots: list
    pair_coordinates: list


class SectorDensity(NamedTuple):
    diagonals: list
    off_diagonals: list
    z2: int
    z2_empty: int


def project_patch(mask, patch_links):
    return sum(((mask >> link) & 1) << bit for bit, link in enumerate(patch_links))


def quotient_chart(geom, pivot, marked_coordinate):
    """Enumerate the pivot-zero complement in the R435 neutral coordinates."""
    pivot_coordinates = [
        1 << i for i, mask in enumerate(geom.basis) if mask & pivot
    ]
    require(pivot_coordinates, "the neutral basis misses the patch pivot")
    removed = pivot_coordinates[0]
    require(sum(bool(marked_coordinate & coordinate)
                for coordinate in pivot_coordinates) % 2 == 1,
            "the marked difference does not flip the pivot")
    chart = [0]
    for i, basis_mask in enumerate(geom.basis):
        coordinate = 1 << i
        if coordinate == removed:
            continue
        if basis_mask & pivot:
            coordinate ^= removed
        chart += [point ^ coordinate for point in chart]
    require(len(chart) == len(set(chart)) == 8192, "wrong neutral quotient dimension")
    return chart


def sector_grid(geom, sector, patch_links, chart, marked_coordinate):
    states = geom.sector_states(sector)
    patterns = [project_patch(x, patch_links) for x in states]
    require(Counter(patterns) == {pattern: 1024 for pattern in range(PATTERN_COUNT)},
            f"sector {sector}: patch pattern count is not 1024 per block entry")
    weights, empty_weights = R435.electric_weights(geom, states)

    pair_roots = []
    for coordinate, weight in enumerate(weights):
        other = coordinate ^ marked_coordinate
        require(states[other] == states[coordinate] ^ geom.marked,
                f"sector {sector}: marked difference left the chart")
        square = weight * weights[other]
        root = isqrt(square)
        require(root * root == square, f"sector {sector}: nonsquare electric product")
        pair_roots.append(root)

    # If the old charge representative has pivot one, move it by the patch cycle.
    correction = marked_coordinate if patterns[0] & 1 else 0
    pair_coordinates = [point ^ correction for point in chart]
    require(all(patterns[c] in REPRESENTATIVE_PATTERNS for c in pair_coordinates),
            f"sector {sector}: quotient representatives have the wrong pivot")
    return SectorGrid(patterns, weights, empty_weights, pair_roots, pair_coordinates)


def patch_density(grid, squared_kernel, marked_kernel, coupling, sector,
                  omit_off_diagonal):
    diagonal_convolution = R435.convolve_with_transform(squared_kernel, grid.weights)
    marked_convolution = R435.convolve_with_transform(marked_kernel, grid.weights)
    diagonal_weights = [d * v for d, v in zip(grid.weights, diagonal_convolution)]
    marked_weights = [r * v for r, v in zip(grid.pair_roots, marked_convolution)]
    z2 = sum(diagonal_weights)
    marked_trace = sum(marked_weights)
    z2_empty = R435.dot(
        grid.empty_weights,
        R435.convolve_with_transform(squared_kernel, grid.empty_weights),
    )

    diagonals = [0] * PATTERN_COUNT
    off_diagonals = [0] * PATTERN_COUNT
    for p, diagonal, off_diagonal in zip(grid.patterns, diagonal_weights, marked_weights):
        diagonals[p] += diagonal
        if not omit_off_diagonal:
            off_diagonals[p] += off_diagonal

    where = f"{coupling} sector {sector}"
    require(sum(diagonals) == z2 and z2 > 0, f"{where}: wrong total density")
    require(sum(off_diagonals) == marked_trace, f"{where}: wrong marked trace")
    for p in REPRESENTATIVE_PATTERNS:
        other = p ^ COMPLEMENT
        a, d, c = diagonals[p], diagonals[other], off_diagonals[p]
        require(c == off_diagonals[other], f"{where}: asymmetric patch block {p}")
        require(a > 0 and d > 0 and 0 <= c and c * c <= a * d,
                f"{where}: patch block {p} is not positive")
        if coupling == "free":
            require(c == 0, f"{where}: nonzero free off-diagonal at patch {p}")
            exponent = 2 * (4 - 2 * p.bit_count())
            require(Fraction(a, d) == Fraction(2) ** exponent,
                    f"{where}: incorrect free diagonal ratio at patch {p}")
        else:
            require(c > 0, f"{where}: missing interacting off-diagonal at patch {p}")
    return SectorDensity(diagonals, off_diagonals, z2, z2_empty)


def fitted_tilt(a, d):
    s, delta = a + d, a - d
    magnitude = TILT_SCALE * abs(delta) // s if s else 0
    return -magnitude if delta < 0 else magnitude


def projector_vectors(tilts):
    vectors = {}
    for p, tilt in tilts.items():
        u, v = TILT_SCALE + tilt, TILT_SCALE - tilt
        vectors[p] = (u, v, u * u + v * v)
    return vectors


def kept_weight(diagonals, off_diagonals, vectors):
    total = Fraction(0)
    for p, (u, v, norm) in vectors.items():
        a, d = diagonals[p], diagonals[p ^ COMPLEMENT]
        c = off_diagonals[p]
        total += Fraction(u * u * a + v * v * d + 2 * u * v * c, norm)
    return total


def repeated_kernels(magnetic, chart, marked_coordinate):
    m0 = [magnetic[c] for c in chart]
    m1 = [magnetic[c ^ marked_coordinate] for c in chart]
    plus = R435.fwht([a * a + b * b for a, b in zip(m0, m1)])
    minus = R435.fwht([a * a - b * b for a, b in zip(m0, m1)])
    product = R435.fwht([a * b for a, b in zip(m0, m1)])
    return plus, minus, product


def repeated_trace(kernels, sigma, delta, gamma, scale):
    sigma_hat, delta_hat, gamma_hat = map(R435.fwht, (sigma, delta, gamma))
    plus, minus, product = kernels
    numerator = sum(
        hp * (s * s + g * g) + hm * d * d + 4 * hx * s * g
        for hp, hm, hx, s, d, g in zip(
            plus, minus, product, sigma_hat, delta_hat, gamma_hat
        )
    )
    return Fraction(numerator, 2 * len(sigma) * scale * scale)


def projected_trace(kernels, grid, vectors, marked_coordinate):
    scale = lcm(*(norm for _, _, norm in vectors.values()))
    sigma, delta, gamma = [], [], []
    for c in grid.pair_coordinates:
        u, v, norm = vectors[grid.patterns[c]]
        a2 = u * u * grid.weights[c]
        b2 = v * v * grid.weights[c ^ marked_coordinate]
        multiplier = scale // norm
        sigma.append(multiplier * (a2 + b2))
        delta.append(multiplier * (a2 - b2))
        gamma.append(multiplier * 2 * u * v * grid.pair_roots[c])
    return repeated_trace(kernels, sigma, delta, gamma, scale)


def check_trace(z2, compressed, kept, label):
    require(0 <= kept <= z2, f"{label}: retained weight outside the original trace")
    require(kept * kept <= z2 * compressed <= z2 * z2,
            f"{label}: repeated trace misses its one-sided bounds")


def emit_coupling(geom, coupling, grids, chart, marked_coordinate, omit_off_diagonal):
    magnetic = R435.magnetic_coefficients(geom, coupling)
    squared_kernel = R435.fwht([m * m for m in magnetic])
    marked_kernel = R435.fwht([
        m * magnetic[c ^ marked_coordinate] for c, m in enumerate(magnetic)
    ])
    densities = [
        patch_density(grid, squared_kernel, marked_kernel, coupling, sector,
                      omit_off_diagonal)
        for sector, grid in zip(R435.SECTORS, grids)
    ]
    diagonals = [sum(values) for values in zip(*(d.diagonals for d in densities))]
    off_diagonals = [sum(values) for values in zip(*(d.off_diagonals for d in densities))]
    z2_full = sum(d.z2 for d in densities)
    require(6 * (diagonals[0] - diagonals[COMPLEMENT]) >= z2_full,
            f"{coupling}: empty versus full patch imbalance is too small")

    tilts = {
        p: fitted_tilt(diagonals[p], diagonals[p ^ COMPLEMENT])
        for p in REPRESENTATIVE_PATTERNS
    }
    plain = projector_vectors(dict.fromkeys(REPRESENTATIVE_PATTERNS, 0))
    fit = projector_vectors(tilts)
    kept_plain = kept_weight(diagonals, off_diagonals, plain)
    kept_fit = kept_weight(diagonals, off_diagonals, fit)
    require((kept_fit - kept_plain) * 6912 >= z2_full,
            f"{coupling}: fitted thermal gain below the registered bound")
    for p in REPRESENTATIVE_PATTERNS:
        other = p ^ COMPLEMENT
        a, d, c, tilt = diagonals[p], diagonals[other], off_diagonals[p], tilts[p]
        gain_numerator = (a - d) * tilt * TILT_SCALE - 2 * c * tilt * tilt
        require(gain_numerator >= 0, f"{coupling}: thermal fit lost weight at patch {p}")
        if coupling == "free":
            require(tilt == (15, 14, 0, -14)[p.bit_count()],
                    f"incorrect free tilt at patch {p}")
        print("block", coupling, p, other, a, d, c, tilt, flush=True)

    kernels = repeated_kernels(magnetic, chart, marked_coordinate)
    for sector, grid, density in zip(R435.SECTORS, grids, densities):
        empty = [grid.empty_weights[c] for c in grid.pair_coordinates]
        empty_repeated = repeated_trace(kernels, empty, empty, [0] * len(empty), 1)
        require(empty_repeated == density.z2_empty,
                f"{coupling} sector {sector}: grouped P0 disagrees with Stage I")

        plain_repeated = projected_trace(kernels, grid, plain, marked_coordinate)
        fit_repeated = projected_trace(kernels, grid, fit, marked_coordinate)
        for name, compressed, vectors in (
            ("P+", plain_repeated, plain), ("fit", fit_repeated, fit)
        ):
            kept = kept_weight(density.diagonals, density.off_diagonals, vectors)
            check_trace(density.z2, compressed, kept, f"{coupling} sector {sector} {name}")
        if coupling == "free":
            require(fit_repeated > plain_repeated,
                    f"free sector {sector}: fitted repeated trace did not improve")
        print("trace", coupling, sector, density.z2, density.z2_empty,
              plain_repeated, fit_repeated)

    print("retention", coupling, kept_plain / z2_full, kept_fit / z2_full)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--basis", choices=("plaquette", "mixed"), default="plaquette")
    parser.add_argument("--mutant", choices=("wrong-patch-bit", "lost-off-diagonal"))
    args = parser.parse_args()

    cube = next(spec for spec in R435.GEOMETRIES if spec["name"] == "cube")
    geom = R435.Geometry(cube, args.basis).validate()
    patch_links = tuple(i for i in range(geom.n_links) if geom.marked >> i & 1)
    if args.mutant == "wrong-patch-bit":
        patch_links = (2, *patch_links[1:])
    require(patch_links == CUBE_PATCH_LINKS, "incorrect indexed xy patch")
    pivot = 1 << patch_links[0]
    marked_coordinate = geom.coordinate(geom.marked)
    chart = quotient_chart(geom, pivot, marked_coordinate)
    grids = [
        sector_grid(geom, sector, patch_links, chart, marked_coordinate)
        for sector in R435.SECTORS
    ]
    for coupling in R435.COUPLINGS:
        emit_coupling(geom, coupling, grids, chart, marked_coordinate,
                      args.mutant == "lost-off-diagonal")


if __name__ == "__main__":
    main()
