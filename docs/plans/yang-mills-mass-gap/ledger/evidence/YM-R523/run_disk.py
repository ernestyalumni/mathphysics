"""Exact-input pressure reduction for the registered R523 disk grid."""

import json
import sys

from dyadic_scalar import Dyadic, expected_coefficients, leading, near_one_log, pi_interval
from disk_spectra import BETAS, DEGREES, traces_from_poisson, traces_from_ratios


def rows(bits, reduction):
    grid = Dyadic(bits)
    pi = pi_interval(grid)
    for beta in BETAS:
        traces = reduction(grid, beta)
        for n in DEGREES:
            z = traces[n]
            lead = leading(grid, pi, beta, n)
            pressure = near_one_log(grid, grid.divide(z, lead))
            first_coefficient = grid.scale(pressure, beta)
            b, _ = expected_coefficients(n)
            second_coefficient = grid.scale(grid.subtract(first_coefficient, grid.exact(b)), beta)
            fields = {
                "partition": z,
                "first": first_coefficient,
                "second": second_coefficient,
            }
            yield {
                "beta": beta,
                "n": n,
                "bits": bits,
                "fields": {key: [format(a, "x"), format(b, "x")]
                           for key, (a, b) in fields.items()},
            }


if __name__ == "__main__":
    reductions = {"poisson": (384, traces_from_poisson), "ratios": (512, traces_from_ratios)}
    if len(sys.argv) != 2 or sys.argv[1] not in reductions:
        raise SystemExit("usage: run_disk.py poisson|ratios")
    for row in rows(*reductions[sys.argv[1]]):
        print(json.dumps(row, sort_keys=True), flush=True)
