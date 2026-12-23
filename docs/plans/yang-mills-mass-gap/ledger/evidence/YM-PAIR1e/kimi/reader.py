import os

for _name in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[_name] = "1"

import argparse
import csv
import hashlib
import json
import math
import re
import sys
import time
from dataclasses import dataclass
from fractions import Fraction

import numpy as np


SOURCE_VERSION = "PAIR1e-independent-numpy-reference-v1"
BETA = Fraction(11949, 5000)
LENGTHS = (
    [Fraction(0)]
    + [BETA * k / 4 for k in range(1, 11)]
    + [BETA + 4]
)
C_STRINGS = ["-1", "-3/4", "-1/2", "-1/4", "0", "1/4", "1/2", "3/4", "1"]
ZERO_KEY = (0, 0, "1")
CONTROL_KEY = (3, 7, "-3/4")
TIER_PARAMS = {
    1: (8, 16, 48),
    2: (10, 24, 72),
    3: (12, 32, 96),
}
CSV_HEADER = [
    "tier",
    "i",
    "j",
    "c",
    "control",
    "m",
    "index",
    "multiplicity",
    "singular",
]

Key = tuple[int, int, str]
Field = tuple[float, float]


def make_grid() -> list[Key]:
    cells: list[Key] = []
    for j in range(12):
        cells.append((0, j, "1"))
    for i in range(1, 12):
        for j in range(i, 12):
            for c in C_STRINGS:
                cells.append((i, j, c))
    if len(cells) != 606 or len(set(cells)) != 606:
        raise RuntimeError("fixed grid construction did not produce 606 distinct cells")
    return cells


GRID = make_grid()
GRID_POSITION = {key: pos for pos, key in enumerate(GRID)}


def canonical_rational(value: Fraction) -> str:
    if value.denominator == 1:
        return str(value.numerator)
    return f"{value.numerator}/{value.denominator}"


def load_selection(path: str) -> tuple[list[Key], dict]:
    with open(path, "r", encoding="utf-8") as handle:
        obj = json.load(handle)

    required = {
        "schema",
        "tier1_primary_sha256",
        "tier1_independent_sha256",
        "keys",
    }
    if not isinstance(obj, dict) or set(obj) != required:
        raise ValueError("selection JSON does not have the exact required schema")
    if obj["schema"] != "PAIR1e-selection-v1":
        raise ValueError("unsupported selection schema")

    for name in ("tier1_primary_sha256", "tier1_independent_sha256"):
        seal = obj[name]
        if not isinstance(seal, str) or re.fullmatch(r"[0-9a-f]{64}", seal) is None:
            raise ValueError(f"{name} is not 64 lowercase hexadecimal characters")

    raw_keys = obj["keys"]
    if not isinstance(raw_keys, list) or len(raw_keys) not in (8, 9):
        raise ValueError("selection must contain eight or nine keys")

    keys: list[Key] = []
    for item in raw_keys:
        if not isinstance(item, dict) or set(item) != {"i", "j", "c"}:
            raise ValueError("invalid selection key object")
        i, j, c = item["i"], item["j"], item["c"]
        if type(i) is not int or type(j) is not int or not isinstance(c, str):
            raise ValueError("selection key types are invalid")
        try:
            rational = Fraction(c)
        except (ValueError, ZeroDivisionError) as exc:
            raise ValueError(f"invalid rational angle string: {c!r}") from exc
        if c != canonical_rational(rational):
            raise ValueError(f"noncanonical rational angle string: {c!r}")
        key = (i, j, c)
        if key not in GRID_POSITION:
            raise ValueError(f"selection key is outside the fixed grid: {key!r}")
        keys.append(key)

    if len(set(keys)) != len(keys):
        raise ValueError("selection keys are not distinct")
    if ZERO_KEY not in keys:
        raise ValueError("selection does not include the zero-field control")
    positions = [GRID_POSITION[key] for key in keys]
    if any(a >= b for a, b in zip(positions, positions[1:])):
        raise ValueError("selection keys are not in original grid order")
    return keys, obj


def field_vectors(key: Key) -> tuple[Field, Field]:
    i, j, c_string = key
    ri = float(LENGTHS[i])
    rj = float(LENGTHS[j])
    c = float(Fraction(c_string))
    sine = math.sqrt(max(0.0, 1.0 - c * c))
    b = (ri, 0.0)
    d = (rj * c, rj * sine)
    return b, d


def modified_bessel_i(order: int, x: float) -> float:
    term = (x / 2.0) ** order / math.factorial(order)
    total = term
    q = x * x / 4.0
    for k in range(1, 60):
        term *= q / (k * (k + order))
        total += term
    if not math.isfinite(total) or total <= 0.0:
        raise ArithmeticError(f"invalid I_{order} series value")
    return total


def z_series(r: float) -> float:
    term = 1.0
    total = 1.0
    q = r * r / 4.0
    for k in range(1, 60):
        term *= q / (k * (k + 1))
        total += term
    if not math.isfinite(total) or total <= 0.0:
        raise ArithmeticError("invalid field normalizer series")
    return total


@dataclass
class Block:
    m: int
    phi: np.ndarray
    phi_h: np.ndarray
    degrees: np.ndarray
    rho: np.ndarray


@dataclass
class FieldData:
    a: np.ndarray
    f: np.ndarray
    quadrature_mass: float


class Engine:
    def __init__(self, j_cap: int, radial_nodes: int, angular_nodes: int):
        self.J = j_cap
        self.n = radial_nodes
        self.N = angular_nodes

        nodes, weights = np.polynomial.legendre.leggauss(radial_nodes)
        u = (nodes + 1.0) / 2.0
        wu = weights / 2.0
        if not np.all(wu > 0.0):
            raise RuntimeError("Gauss-Legendre weights are not positive")

        self.u_nodes = u
        theta = 2.0 * np.pi * np.arange(angular_nodes, dtype=float) / angular_nodes
        self.theta_grid = np.tile(theta, radial_nodes)
        self.u_grid = np.repeat(u, angular_nodes)
        self.sqrt_u_grid = np.sqrt(self.u_grid)
        self.cos_theta = np.cos(self.theta_grid)
        self.sin_theta = np.sin(self.theta_grid)
        self.w = np.repeat(wu, angular_nodes) / angular_nodes
        self.w = np.ascontiguousarray(self.w, dtype=np.float64)

        i1 = modified_bessel_i(1, float(BETA))
        self.rho = np.array(
            [modified_bessel_i(j + 1, float(BETA)) / i1 for j in range(j_cap + 1)],
            dtype=np.float64,
        )
        self.rho[0] = 1.0

        self.exp_theta = {
            signed_n: np.exp(1j * signed_n * self.theta_grid)
            for signed_n in range(-j_cap, j_cap + 1)
        }

        self.blocks: list[Block] = []
        self.orthonormal_max_error = 0.0
        for m in range(j_cap + 1):
            self.blocks.append(self._make_block(m))

        self.output_per_cell = sum(block.degrees.size for block in self.blocks)
        self.full_spectrum_size = sum((j + 1) ** 2 for j in range(j_cap + 1))
        expanded_size = self.blocks[0].degrees.size + 2 * sum(
            block.degrees.size for block in self.blocks[1:]
        )
        if expanded_size != self.full_spectrum_size:
            raise RuntimeError("frequency multiplicity count is inconsistent")

        self.field_cache: dict[Field, FieldData] = {}

    def _make_block(self, m: int) -> Block:
        columns: list[np.ndarray] = []
        degrees: list[int] = []
        alpha = m
        u = self.u_nodes

        for degree in range(m, self.J + 1):
            for k in range((degree - m) // 2 + 1):
                gamma = degree - m - 2 * k

                polynomial = np.zeros_like(u)
                u_minus_one = u - 1.0
                for ell in range(k + 1):
                    coefficient = math.comb(k + alpha, ell) * math.comb(
                        k + gamma, k - ell
                    )
                    polynomial += (
                        coefficient
                        * np.power(u_minus_one, k - ell)
                        * np.power(u, ell)
                    )

                norm_squared = (
                    (2 * k + alpha + gamma + 1)
                    * math.factorial(k)
                    * math.factorial(k + alpha + gamma)
                    / (
                        math.factorial(k + alpha)
                        * math.factorial(k + gamma)
                    )
                )
                radial = (
                    math.sqrt(norm_squared)
                    * np.power(u, gamma / 2.0)
                    * np.power(1.0 - u, alpha / 2.0)
                    * polynomial
                )
                radial_grid = np.repeat(radial, self.N)

                signed_ns = (0,) if gamma == 0 else (-gamma, gamma)
                for signed_n in signed_ns:
                    columns.append(radial_grid * self.exp_theta[signed_n])
                    degrees.append(degree)

        phi = np.column_stack(columns).astype(np.complex128, copy=False)
        phi_h = phi.conj().T
        degree_array = np.asarray(degrees, dtype=np.int64)
        p = degree_array.size

        gram = phi_h @ (self.w[:, None] * phi)
        error = float(np.max(np.abs(gram - np.eye(p, dtype=np.complex128))))
        self.orthonormal_max_error = max(self.orthonormal_max_error, error)
        if error > 1.0e-8:
            raise RuntimeError(
                f"discrete orthonormality failed for m={m}: error={error:.3e}"
            )

        return Block(
            m=m,
            phi=phi,
            phi_h=phi_h,
            degrees=degree_array,
            rho=self.rho[degree_array],
        )

    def get_field(self, field: Field) -> FieldData:
        key = (float(field[0]), float(field[1]))
        cached = self.field_cache.get(key)
        if cached is not None:
            return cached

        bx, by = key
        radius = math.hypot(bx, by)
        dot = self.sqrt_u_grid * (bx * self.cos_theta + by * self.sin_theta)
        raw_a = np.exp(dot) / z_series(radius)
        mass = float(np.dot(self.w, raw_a))
        if not math.isfinite(mass) or mass <= 0.0:
            raise RuntimeError("field quadrature mass is not positive and finite")
        a = np.ascontiguousarray(raw_a / mass)

        block0 = self.blocks[0]
        coefficients = block0.phi_h @ (self.w * a)
        f_complex = block0.phi @ (block0.rho * coefficients)
        if not np.all(np.isfinite(f_complex)):
            raise RuntimeError("row normalizer is not finite")

        real_scale = max(1.0, float(np.max(np.abs(f_complex.real))))
        imaginary_error = float(np.max(np.abs(f_complex.imag)))
        if imaginary_error > 1.0e-8 * real_scale:
            raise RuntimeError(
                f"row normalizer has excessive imaginary part: {imaginary_error:.3e}"
            )

        f = np.ascontiguousarray(f_complex.real, dtype=np.float64)
        if not np.all(np.isfinite(f)) or not np.all(f > 0.0):
            raise RuntimeError("row normalizer is not strictly positive and finite")

        data = FieldData(a=a, f=f, quadrature_mass=mass)
        self.field_cache[key] = data
        return data

    @staticmethod
    def checked_cholesky(gram: np.ndarray, label: str) -> np.ndarray:
        if not np.all(np.isfinite(gram)):
            raise RuntimeError(f"{label} Gram matrix is not finite")
        scale = max(1.0, float(np.max(np.abs(gram))))
        hermitian_error = float(np.max(np.abs(gram - gram.conj().T)))
        if hermitian_error > 1.0e-8 * scale:
            raise RuntimeError(f"{label} Gram matrix is not numerically Hermitian")
        gram = (gram + gram.conj().T) * 0.5
        try:
            factor = np.linalg.cholesky(gram)
        except np.linalg.LinAlgError as exc:
            raise RuntimeError(f"{label} Gram matrix is not positive definite") from exc
        if not np.all(np.isfinite(factor)):
            raise RuntimeError(f"{label} Cholesky factor is not finite")
        return factor

    def compute(self, b: Field, d: Field):
        b_data = self.get_field(b)
        d_data = self.get_field(d)

        weight_x = self.w * (b_data.a / d_data.f)
        weight_y = self.w * (d_data.a / b_data.f)
        if (
            not np.all(np.isfinite(weight_x))
            or not np.all(np.isfinite(weight_y))
            or not np.all(weight_x > 0.0)
            or not np.all(weight_y > 0.0)
        ):
            raise RuntimeError("Gram quadrature weights are not positive and finite")

        spectra: list[np.ndarray] = []
        for block in self.blocks:
            gram_x = block.phi_h @ (block.phi * weight_x[:, None])
            gram_y = block.phi_h @ (block.phi * weight_y[:, None])
            chol_x = self.checked_cholesky(gram_x, "X")
            chol_y = self.checked_cholesky(gram_y, "Y")

            # If G_X=L_X L_X^H and G_Y=L_Y L_Y^H, the nonzero singular
            # values of the quadrature kernel are those of L_X^H D L_Y.
            core = chol_x.conj().T @ (block.rho[:, None] * chol_y)
            singular = np.linalg.svd(core, compute_uv=False)
            singular = np.sort(np.asarray(singular, dtype=np.float64))[::-1]

            if singular.size != block.degrees.size:
                raise RuntimeError("incorrect block spectrum length")
            if not np.all(np.isfinite(singular)) or np.any(singular < 0.0):
                raise RuntimeError("invalid singular value in block spectrum")
            spectra.append(singular)

        expanded_parts = []
        for block, singular in zip(self.blocks, spectra):
            expanded_parts.append(
                singular if block.m == 0 else np.repeat(singular, 2)
            )
        full = np.sort(np.concatenate(expanded_parts))[::-1]
        if full.size != self.full_spectrum_size:
            raise RuntimeError("incorrect multiplicity-expanded spectrum length")

        return spectra, float(full[0]), float(full[1])

    def max_field_mass_error(self) -> float:
        if not self.field_cache:
            return 0.0
        return max(
            abs(data.quadrature_mass - 1.0) for data in self.field_cache.values()
        )


def sha256_file(path: str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while True:
            chunk = handle.read(1 << 20)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def run_tier(
    tier: int,
    cells: list[Key],
    handle,
) -> tuple[dict, dict[Key, float]]:
    writer = csv.writer(handle, lineterminator="\n")
    writer.writerow(CSV_HEADER)

    j_cap, radial_nodes, angular_nodes = TIER_PARAMS[tier]
    engine = Engine(j_cap, radial_nodes, angular_nodes)

    main_second: dict[Key, float] = {}
    row_count = 0
    zero_count = 0
    max_zero_error = 0.0
    max_top_deviation = 0.0
    control_errors: dict[str, float] = {}

    def emit(key: Key, control: str, b: Field, d: Field) -> float:
        nonlocal row_count, zero_count, max_zero_error, max_top_deviation

        try:
            spectra, top, second = engine.compute(b, d)
        except Exception as exc:
            raise RuntimeError(
                f"diagnostic failed for tier={tier}, key={key}, control={control}: {exc}"
            ) from exc

        top_deviation = abs(top - 1.0)
        max_top_deviation = max(max_top_deviation, top_deviation)
        if top_deviation > 1.0e-6:
            raise RuntimeError(
                f"top singular check failed at {key}, {control}: "
                f"top={top:.17g}, deviation={top_deviation:.3e}"
            )
        if not math.isfinite(second) or not (0.0 <= second <= 0.62):
            raise RuntimeError(
                f"second singular consistency check failed at {key}, {control}: "
                f"s2={second:.17g}"
            )

        if key == ZERO_KEY:
            zero_count += 1
            zero_error = abs(second - float(engine.rho[1]))
            max_zero_error = max(max_zero_error, zero_error)
            if zero_error > 1.0e-8:
                raise RuntimeError(
                    f"zero-field series check failed: computed={second:.17g}, "
                    f"series={engine.rho[1]:.17g}, error={zero_error:.3e}"
                )

        for block, singular in zip(engine.blocks, spectra):
            multiplicity = 1 if block.m == 0 else 2
            for index, value in enumerate(singular):
                writer.writerow(
                    [
                        tier,
                        key[0],
                        key[1],
                        key[2],
                        control,
                        block.m,
                        index,
                        multiplicity,
                        format(float(value), ".17g"),
                    ]
                )
                row_count += 1

        return second

    for key in cells:
        b, d = field_vectors(key)
        main_second[key] = emit(key, "main", b, d)

    if tier == 1:
        if CONTROL_KEY not in main_second:
            raise RuntimeError("fixed-grid counterpart of manufactured controls is absent")
        b, d = field_vectors(CONTROL_KEY)

        swap_second = emit(CONTROL_KEY, "swap", d, b)
        swap_error = abs(swap_second - main_second[CONTROL_KEY])
        control_errors["swap"] = swap_error
        if swap_error > 1.0e-8:
            raise RuntimeError(
                f"swap invariance failed: absolute error={swap_error:.3e}"
            )

        reverse_b = (-b[0], -b[1])
        reverse_d = (-d[0], -d[1])
        reverse_second = emit(CONTROL_KEY, "reverse", reverse_b, reverse_d)
        reverse_error = abs(reverse_second - main_second[CONTROL_KEY])
        control_errors["reverse"] = reverse_error
        if reverse_error > 1.0e-8:
            raise RuntimeError(
                f"reverse invariance failed: absolute error={reverse_error:.3e}"
            )

    expected_rank = 606 if tier == 1 else len(cells)
    if len(main_second) != expected_rank:
        raise RuntimeError(
            f"rank has {len(main_second)} values instead of {expected_rank}"
        )
    if zero_count != 1:
        raise RuntimeError(f"expected exactly one zero-field diagnostic, got {zero_count}")

    expected_rows = (
        len(cells) + (2 if tier == 1 else 0)
    ) * engine.output_per_cell
    if row_count != expected_rows:
        raise RuntimeError(
            f"CSV contains {row_count} data rows instead of {expected_rows}"
        )

    rank_values = list(main_second.values())
    summary = {
        "source_version": SOURCE_VERSION,
        "status": "complete",
        "tier": tier,
        "J": j_cap,
        "radial_nodes": radial_nodes,
        "angular_nodes": angular_nodes,
        "main_cells": len(cells),
        "manufactured_controls": 2 if tier == 1 else 0,
        "csv_data_rows": row_count,
        "singular_values_per_cell_before_multiplicity": engine.output_per_cell,
        "full_spectrum_size_with_multiplicity": engine.full_spectrum_size,
        "rank_count": len(main_second),
        "second_singular_min": float(min(rank_values)),
        "second_singular_max": float(max(rank_values)),
        "max_top_singular_deviation": float(max_top_deviation),
        "max_zero_field_series_error": float(max_zero_error),
        "control_absolute_errors": control_errors,
        "basis_orthonormal_max_error": float(engine.orthonormal_max_error),
        "max_field_quadrature_mass_error_before_normalization": float(
            engine.max_field_mass_error()
        ),
        "python": sys.version,
        "numpy": np.__version__,
        "thread_environment": {
            name: os.environ[name]
            for name in (
                "OPENBLAS_NUM_THREADS",
                "OMP_NUM_THREADS",
                "MKL_NUM_THREADS",
            )
        },
    }

    if tier in (2, 3):
        summary["selected_values_in_grid_order"] = [
            {
                "i": key[0],
                "j": key[1],
                "c": key[2],
                "second_singular": float(main_second[key]),
            }
            for key in cells
        ]

    return summary, main_second


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--tier", type=int, required=True, choices=(1, 2, 3))
    parser.add_argument("--output", required=True)
    parser.add_argument("--selection")
    args = parser.parse_args()

    if args.tier == 1:
        if args.selection is not None:
            parser.error("--selection is only used for tiers 2 and 3")
        cells = GRID.copy()
        selection_obj = None
    else:
        if args.selection is None:
            parser.error("--selection is required for tiers 2 and 3")
        cells, selection_obj = load_selection(args.selection)

    if os.path.lexists(args.output):
        raise SystemExit(f"refusing to overwrite existing output: {args.output}")

    started = time.perf_counter()
    try:
        handle = open(args.output, "x", encoding="utf-8", newline="")
    except FileExistsError as exc:
        raise SystemExit(f"refusing to overwrite existing output: {args.output}") from exc

    with handle:
        summary, _ = run_tier(args.tier, cells, handle)

    summary["wall_seconds"] = float(time.perf_counter() - started)
    summary["output_sha256"] = sha256_file(args.output)
    try:
        summary["source_sha256"] = sha256_file(os.path.abspath(__file__))
    except (NameError, OSError):
        summary["source_sha256"] = None

    if selection_obj is not None:
        summary["selection_sha256"] = sha256_file(args.selection)
        summary["tier1_primary_sha256"] = selection_obj["tier1_primary_sha256"]
        summary["tier1_independent_sha256"] = selection_obj[
            "tier1_independent_sha256"
        ]

    print(
        "PAIR1e-summary "
        + json.dumps(summary, sort_keys=True, separators=(",", ":"), allow_nan=False),
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
