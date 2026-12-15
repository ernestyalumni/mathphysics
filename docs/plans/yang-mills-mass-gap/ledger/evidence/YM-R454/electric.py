#!/usr/bin/env python3
"""YM-R454 exact sector traces in the six-link electric character basis."""

from collections import Counter
import sys


SITES = (0, 1)
X, Y, Z = AXES = (0, 1, 2)
PLANES = ((X, Y), (X, Z), (Y, Z))
LINK_COUNT = 6
CASES = (("A", 16, 1), ("B", 3, 1), ("C", 3, 2), ("Z", 2, 0))
PERIODS = (1, 2, 3, 4, 8)
SECTORS = range(8)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def shift(site, axis):
    return 1 - site if axis == Z else site


def link(site, axis):
    return 1 << (3 * site + axis)


def plaquette_masks():
    faces = tuple(
        link(site, a) ^ link(shift(site, a), b) ^ link(shift(site, b), a) ^ link(site, b)
        for site in SITES
        for a, b in PLANES
    )
    expected = Counter({
        0: 2,
        link(0, X) ^ link(1, X): 2,
        link(0, Y) ^ link(1, Y): 2,
    })
    require(Counter(faces) == expected, "wrong collapsed incidence or missing indexed face")
    return faces


def gauge_stars():
    stars = [0] * len(SITES)
    for site in SITES:
        for axis in AXES:
            edge = link(site, axis)
            stars[site] ^= edge
            stars[shift(site, axis)] ^= edge
    require(stars == [link(0, Z) ^ link(1, Z)] * 2, "wrong distinct intersite bonds")
    return stars


def charge(mask, cuts):
    return sum(((mask & seam).bit_count() & 1) << axis for axis, seam in enumerate(cuts))


def sector_masks():
    stars = gauge_stars()
    cuts = (link(0, X) ^ link(1, X), link(0, Y) ^ link(1, Y), link(1, Z))
    sectors = [[] for _ in SECTORS]
    for mask in range(1 << LINK_COUNT):
        if all((mask & star).bit_count() % 2 == 0 for star in stars):
            sectors[charge(mask, cuts)].append(mask)
    require(all(len(sector) == 4 for sector in sectors), "wrong electric sector dimensions")
    return sectors


def spatial_coefficients(faces, c0, c1):
    coefficients = {0: 1}
    for face in faces:
        updated = {}
        for mask, weight in coefficients.items():
            updated[mask] = updated.get(mask, 0) + c0 * weight
            shifted = mask ^ face
            updated[shifted] = updated.get(shifted, 0) + c1 * weight
        coefficients = updated
    require(sum(coefficients.values()) == (c0 + c1) ** len(faces),
            "spatial character polynomial lost a factor")
    return coefficients


def electric_weight(mask, c0, c1):
    degree = mask.bit_count()
    return c0 ** (LINK_COUNT - degree) * c1 ** degree


def sector_matrix(currents, weights, magnetic):
    return [[magnetic.get(row ^ column, 0) * weight
             for column, weight in zip(currents, weights)] for row in currents]


def multiply(left, right):
    columns = tuple(zip(*right))
    return [[sum(a * b for a, b in zip(row, column)) for column in columns] for row in left]


def traces(matrix):
    size = len(matrix)
    power = [[int(i == j) for j in range(size)] for i in range(size)]
    moments = {}
    for period in range(1, PERIODS[-1] + 1):
        power = multiply(power, matrix)
        if period in PERIODS:
            moments[period] = sum(row[i] for i, row in enumerate(power))
    return moments


def sector_traces(sectors, faces, c0, c1):
    magnetic = spatial_coefficients(faces, c0, c1)
    require(set(magnetic) == set(sectors[0]), "spatial convolution chart is not the neutral sector")
    result = []
    for currents in sectors:
        weights = [electric_weight(mask, c0, c1) for mask in currents]
        matrix = sector_matrix(currents, weights, magnetic)
        moments = traces(matrix)
        direct_second = sum(
            left * right * magnetic[a ^ b] ** 2
            for a, left in zip(currents, weights)
            for b, right in zip(currents, weights)
        )
        require(moments[2] == direct_second, "matrix squared trace disagrees with direct current sum")
        result.append(moments)
    return result


def main():
    if len(sys.argv) != 1:
        raise SystemExit("usage: python3 electric.py")
    faces, sectors = plaquette_masks(), sector_masks()
    for case, c0, c1 in CASES:
        moments = sector_traces(sectors, faces, c0, c1)
        for period in PERIODS:
            for sector in SECTORS:
                value = moments[sector][period]
                if case == "Z":
                    expected = c0 ** (2 * LINK_COUNT * period) if sector == 0 else 0
                    require(value == expected, "constant-action sector check failed")
                else:
                    require(value > 0, "interacting electric sector has no positive trace")
                print(case, period, sector, value)


if __name__ == "__main__":
    main()
