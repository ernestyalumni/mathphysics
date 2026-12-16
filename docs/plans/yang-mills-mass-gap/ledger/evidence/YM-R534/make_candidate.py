"""Generate dyadic Laurent candidates by a small inverse FFT.

All outputs are approximate candidates until the exact verifier succeeds.
"""

from argparse import ArgumentParser
from itertools import product
import json
from pathlib import Path

import numpy as np

from geometry import hessian, ledger_rows

BITS = 44


def offsets(dimension, radius):
    return [r for r in product(range(-radius, radius+1), repeat=dimension)
            if sum(map(abs, r)) <= radius]


def inverse_samples(n, dim, matrices):
    phases = np.exp(2j*np.pi*np.arange(n)/float(n))
    points = np.array(list(np.ndindex(*(n,)*4)), dtype=np.int16)
    inverses = np.empty((len(points), dim, dim), dtype=np.complex128)
    shifted = [(np.array(r, dtype=np.int16), minus) for r, minus in matrices.items()]
    max_residual = 0.0
    for start in range(0, len(points), 96):
        batch = points[start:start+96]
        local = np.zeros((len(batch), dim, dim), dtype=np.complex128)
        for r, value in shifted:
            phase = phases[(batch @ r) % n]
            local += phase[:, None, None]*value[None, :, :]
        inverse = np.linalg.inv(local)
        residual = np.max(np.abs(local @ inverse-np.eye(dim)))
        max_residual = max(float(residual), max_residual)
        inverses[start:start+len(batch)] = inverse
    return inverses, max_residual


def candidates(n, dim, inverses, maximum_radius):
    rs = offsets(4, maximum_radius)
    coefficients = {r: np.zeros((dim, dim), dtype=np.float64) for r in rs}
    max_imaginary = 0.0
    for i in range(dim):
        # Transform one matrix row at a time to bound peak memory at n=12.
        values = inverses[:, i, :].reshape((n,)*4+(dim,))
        fourier = np.fft.fftn(values, axes=(0, 1, 2, 3))/(n**4)
        for offset, coefficient in coefficients.items():
            term = fourier[tuple(r % n for r in offset)]
            coefficient[i, :] = term.real
            max_imaginary = max(float(np.max(np.abs(term.imag))), max_imaginary)
    rounded = {}
    for r, block in coefficients.items():
        mirror = tuple(-k for k in r)
        pre = np.rint((block + coefficients[mirror].T)*2**(BITS-1))
        if not np.all(np.isfinite(pre)) or np.max(np.abs(pre)) >= 2**61:
            raise ArithmeticError("candidate cannot be represented safely")
        rounded[r] = pre.astype(np.int64)
    return rounded, max_imaginary


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mesh", type=int, choices=(8, 12, 14), required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    n = args.mesh
    radii = {8: (2, 3), 12: (4, 5), 14: (5, 6)}[n]
    dim, _, matrices = hessian(4)
    inverses, numerical_residual = inverse_samples(n, dim, matrices)
    all_candidates, imag = candidates(n, dim, inverses, radii[-1])
    del inverses
    drows = list(ledger_rows(matrices))
    for radius in radii:
        chosen = {r: block for r, block in all_candidates.items() if sum(map(abs, r)) <= radius}
        record = {"dim": dim, "bits": BITS, "D": drows}
        path = args.out / f"mesh{n}-radius{radius}.json"
        entry_count = 0
        with path.open("x", encoding="utf-8") as out:
            out.write(json.dumps(record, separators=(",", ":"))[:-1] + ',"P":[')
            for row in ledger_rows(chosen):
                if entry_count:
                    out.write(",")
                out.write(json.dumps(row, separators=(",", ":")))
                entry_count += 1
            out.write("]}\n")
        print(f"{n=} {radius=} Laurent_blocks={len(chosen)} D_entries={len(drows)} "
              f"P_entries={entry_count} inverse_sample_residual={numerical_residual:.8e} "
              f"retained_imaginary={imag:.8e}")


if __name__ == "__main__":
    main()
