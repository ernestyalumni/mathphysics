"""Primary synthetic mathematical diagnostic; directed certificates are separate."""
import argparse
import csv
from fractions import Fraction
from functools import lru_cache
import json
import math
from pathlib import Path
import re

import numpy as np

BETA = 11949 / 5000
LENGTHS = [i * BETA / 4 for i in range(11)] + [BETA + 4]
COSINES = [Fraction(i, 4) for i in range(-4, 5)]
GRID = [
    (i, j, str(c))
    for i in range(12)
    for j in range(i, 12)
    for c in ([Fraction(1)] if i == 0 else COSINES)
]
TIERS = {1: (8, 16, 48), 2: (10, 24, 72), 3: (12, 32, 96)}
HEADER = [
    "tier", "i", "j", "c", "control", "m", "index",
    "multiplicity", "singular",
]
ZERO = (0, 0, "1")
CONTROL_KEY = (3, 7, "-3/4")


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def factorial_series(length, n):
    """Sum (length**2/4)**k/(k!*(k+n+1)!), k=0..80."""
    value = 1.0 / math.factorial(n + 1)
    terms = [value]
    field_square = (length / 2) ** 2
    for k in range(1, 81):
        value *= field_square / (k * (k + n + 1))
        terms.append(value)
    return math.fsum(terms)


@lru_cache(maxsize=None)
def tilt_series(length, cap):
    z = factorial_series(length, 0)
    ratios = np.array([
        (length / 2) ** n * factorial_series(length, n) / z
        for n in range(cap + 1)
    ])
    return z, ratios


class DiskHarmonics:
    def __init__(self, cap, radial, angular):
        self.cap = cap
        gauss, mass = np.polynomial.legendre.leggauss(radial)
        u = (gauss + 1) / 2
        phi = 2 * np.pi * np.arange(angular) / angular
        # Point order is radial outer, angle inner.
        s = (np.sqrt(u)[:, None] * np.cos(phi)).ravel()
        t = (np.sqrt(u)[:, None] * np.sin(phi)).ravel()
        w = np.repeat(1 - u, angular)
        weights = np.repeat(mass / (2 * angular), angular)
        self.points = np.column_stack((s, t))
        self.z_beta, self.rho_beta = tilt_series(BETA, cap)
        self.blocks = []
        require(abs(float(np.sum(weights)) - 1) <= 3e-15, "disk mass")
        for m in range(cap + 1):
            powers = [
                (p, degree - p)
                for degree in range(cap - m + 1)
                for p in range(degree + 1)
            ]
            values = np.column_stack([
                np.sqrt(weights) * w ** (m / 2) * s ** p * t ** q
                for p, q in powers
            ])
            # Exact Haar orthogonalization would preserve the degree ordering,
            # producing an orthonormal harmonic basis within this mode.
            basis, triangular = np.linalg.qr(values, mode="reduced")
            gram_error = np.max(np.abs(basis.T @ basis - np.eye(len(powers))))
            require(float(gram_error) < 1e-10, "QR orthogonality")
            require(np.min(np.abs(np.diag(triangular))) > 0, "QR rank")
            degrees = np.array([m + p + q for p, q in powers])
            coefficients = self.z_beta * self.rho_beta[degrees]
            self.blocks.append((basis, coefficients, degrees))

    def row_weight(self, own, other):
        own_length = float(np.linalg.norm(own))
        other_length = float(np.linalg.norm(other))
        own_z, _ = tilt_series(own_length, self.cap)
        _, other_rho = tilt_series(other_length, self.cap)
        field_projection = self.points @ own
        if other_length == 0:
            row_marginal = np.full(len(self.points), self.z_beta)
        else:
            projection = self.points @ (other / other_length)
            require(np.max(np.abs(projection)) <= 1 + 1e-12,
                    "invalid unit-disk projection")
            previous = np.ones_like(projection)
            current = 2 * projection
            row_marginal = np.ones_like(projection)
            for j in range(1, self.cap + 1):
                row_marginal += ((j + 1) * self.rho_beta[j] * other_rho[j]
                                 * current)
                previous, current = current, 2 * projection * current - previous
            row_marginal *= self.z_beta
        require(np.all(np.isfinite(row_marginal))
                and np.min(row_marginal) > 0, "invalid cap normalizer")
        return np.exp(field_projection) / (own_z * row_marginal)

    def spectrum(self, b, d):
        wx = self.row_weight(b, d)
        wy = self.row_weight(d, b)
        spectra = []
        for basis, coefficients, degrees in self.blocks:
            gx = basis.T @ (wx[:, None] * basis)
            gy = basis.T @ (wy[:, None] * basis)
            lx = np.linalg.cholesky((gx + gx.T) / 2)
            ly = np.linalg.cholesky((gy + gy.T) / 2)
            matrix = lx.T @ (coefficients[:, None] * ly)
            singular = np.linalg.svd(matrix, compute_uv=False)
            require(len(singular) == len(degrees)
                    and np.all(np.isfinite(singular))
                    and np.min(singular) >= 0, "invalid block spectrum")
            if not np.any(b) and not np.any(d):
                expected = np.sort(self.rho_beta[degrees])[::-1]
                require(np.max(np.abs(singular - expected)) <= 1e-8,
                        "zero field full harmonic spectrum")
            spectra.append(singular)
        return spectra


def fields(key, control):
    i, j, cosine = key
    c = float(Fraction(cosine))
    b = np.array([LENGTHS[i], 0.0])
    d = np.array([LENGTHS[j] * c, LENGTHS[j] * math.sqrt(1 - c * c)])
    if control == "swap":
        b, d = d, b
    elif control == "reverse":
        b, d = -b, -d
    elif control != "main":
        raise ValueError("unknown control")
    return b, d


def centered_singular(spectra, cap):
    require(sum((1 if m == 0 else 2) * len(s) for m, s in enumerate(spectra))
            == (cap + 1) * (cap + 2) * (2 * cap + 3) // 6,
            "full singular dimension")
    ordered = sorted(
        [float(value)
         for m, spectrum in enumerate(spectra)
         for value in spectrum
         for _ in range(1 if m == 0 else 2)],
        reverse=True,
    )
    require(abs(ordered[0] - 1) <= 1e-6, "top singular")
    require(0 <= ordered[1] <= .62, "loose centered diagnostic range")
    return ordered[1]


def load_selection(path):
    raw = json.loads(path.read_text(encoding="utf-8"))
    require(set(raw) == {
        "schema", "tier1_primary_sha256", "tier1_independent_sha256", "keys",
    }, "selection schema")
    require(raw["schema"] == "PAIR1e-selection-v1", "selection version")
    for name in ("tier1_primary_sha256", "tier1_independent_sha256"):
        require(isinstance(raw[name], str) and
                re.fullmatch(r"[0-9a-f]{64}", raw[name]), "selection seal")
    require(isinstance(raw["keys"], list), "selection list")
    keys = []
    for item in raw["keys"]:
        require(set(item) == {"i", "j", "c"}, "selection row")
        require(type(item["i"]) is int and type(item["j"]) is int
                and isinstance(item["c"], str), "selection types")
        keys.append((item["i"], item["j"], item["c"]))
    require(len(keys) in (8, 9) and len(set(keys)) == len(keys)
            and ZERO in keys, "selection cardinality")
    require(keys == [key for key in GRID if key in keys],
            "selection grid membership/order")
    return keys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tier", type=int, choices=TIERS, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--selection", type=Path)
    args = parser.parse_args()
    require(len(GRID) == 606 and len(set(GRID)) == 606, "fixed grid")
    require((args.tier == 1) == (args.selection is None), "selection/tier")
    keys = GRID if args.tier == 1 else load_selection(args.selection)
    cap, radial, angular = TIERS[args.tier]
    disk = DiskHarmonics(cap, radial, angular)
    cases = [(key, "main") for key in keys]
    if args.tier == 1:
        cases += [(CONTROL_KEY, "swap"), (CONTROL_KEY, "reverse")]
    centered = {}
    with args.output.open("x", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(HEADER)
        for key, control in cases:
            spectra = disk.spectrum(*fields(key, control))
            second = centered_singular(spectra, cap)
            if key == ZERO:
                expected = disk.rho_beta[1]
                require(abs(second - expected) <= 1e-8, "zero field")
            if control == "main":
                centered[key] = second
            else:
                require(abs(second - centered[key]) <= 1e-8,
                        "manufactured invariance")
            for m, singular in enumerate(spectra):
                for index, value in enumerate(singular):
                    writer.writerow([args.tier, *key, control, m, index,
                                     1 if m == 0 else 2, format(float(value), ".17g")])
            output.flush()
    print("completed", len(cases), "cells", "tier", args.tier,
          "J", cap, "radial", radial, "angular", angular)


if __name__ == "__main__":
    main()
