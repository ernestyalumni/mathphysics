"""Independent scalar determinant and quadrature sensitivity for YM-N09."""

import math
import re
import sys
from pathlib import Path

import numpy as np

# Positive Gauss-Legendre weights, ordered by increasing positive node.
WEIGHTS = np.array(
    [0.2491470458134028, 0.2334925365383548, 0.2031674267230659,
     0.1600783285433462, 0.1069393259953184, 0.0471753363865118]
)


def compare_rules(report):
    for cell in report.split("\n\n"):
        header = re.search(r"(?m)^([BCDE][46]-a[012]+): beta=([\d.]+)", cell)
        if header is None:
            continue
        label, beta = header[1], float(header[2])
        rows = re.findall(r"z=([\d.]+):\s+([-+\d.]+) \+- ([\d.]+)", cell)
        z, even_pair, error = np.array(rows, dtype=float).T

        # Piecewise linear in z^2, with the first/last segments extrapolated.
        knots = np.r_[0, z, 1]
        piecewise_weights = np.zeros(len(z))
        for start, end in zip(knots[:-1], knots[1:]):
            i = min(max(np.searchsorted(z, start, side="right") - 1, 0), len(z) - 2)
            width = end - start
            moment = (end**3 - start**3) / 3
            amount = (moment - z[i] ** 2 * width) / (z[i + 1] ** 2 - z[i] ** 2)
            piecewise_weights[i : i + 2] += (width - amount, amount)

        print(f"{label:8} GL12 SE={beta * np.linalg.norm(WEIGHTS * error):.6f}")
        for degree in (2, 4, 6, None):
            if degree is None:
                weights = piecewise_weights
                fit = "piecewise"
            else:
                orders = 2 * np.arange(degree // 2 + 1)
                matrix = z[:, None] ** orders
                weights = (1 / (orders + 1)) @ np.linalg.pinv(matrix / error[:, None]) / error
                residuals = (even_pair - matrix @ np.linalg.lstsq(
                    matrix / error[:, None], even_pair / error, rcond=None
                )[0]) / error
                fit = f"deg {degree}, chi2={residuals @ residuals:.2f}/{len(z) - len(orders)}"
            delta = beta * (weights - WEIGHTS)
            # Same node estimates enter both rules.
            print(f"  {fit:23} shift={delta @ even_pair:+.6f} SE={np.linalg.norm(delta * error):.6f}")


def log_determinants(v, count):
    """Positive -log r for one, two, and three twisted axes."""
    start, end = -8.0, 5.0
    step = (end - start) / count
    totals = np.zeros(3)
    for i in range(count + 1):
        t = math.exp(start + i * step)
        if t < 0.07:
            # Jacobi transform for small t. Form the difference without cancellation.
            theta = [math.exp(-j * j / (4 * t)) for j in range(1, 13)]
            base = 1 + 2 * sum(theta)
            diff = 4 * sum(theta[::2])
            shifted = base - diff
            prefactor = (4 * math.pi * t) ** -1.5
        else:
            # Momentum heat trace on a unit circle, integer or half-integer modes.
            base = 1 + 2 * sum(math.exp(-4 * math.pi**2 * t * j * j) for j in range(1, 13))
            shifted = 2 * sum(math.exp(-4 * math.pi**2 * t * (j + 0.5) ** 2) for j in range(12))
            diff = base - shifted
            prefactor = 1.0
        simpson = 1 if i in (0, count) else (4 if i % 2 else 2)
        scale = simpson * 0.5 * math.exp(-v * v * t) * prefactor * diff
        totals += [scale * base ** (3 - p) * sum(
            base ** (p - 1 - j) * shifted**j for j in range(p)
        ) for p in (1, 2, 3)]
    return totals * (step / 3)


def scalar_mass(x):
    """Dimensionless mass times the length of the winding string."""
    return x * x * math.sqrt(1 - 2 * math.pi / (3 * x * x))


def check_crossings():
    target = math.exp(-1 / 45)
    print(f"cutoffs: {target:.15f}, {1 - math.sqrt(2 * target - 1):.15f}")
    multiplicities = np.array([3, 3, 1])
    for name in ("one ratio", "three ratios"):
        low, high = 1.75, 2.2
        for _ in range(32):
            x = (low + high) / 2
            ratios = np.exp(-log_determinants(2 * scalar_mass(x), 1024))
            if name == "one ratio":
                upper = (1 + ratios[0] ** 2) / 2
            else:
                upper = (1 + multiplicities @ ratios**2) / 8
            if upper < target:
                low = x
            else:
                high = x
        print(f"{name} crossing x={(low + high) / 2:.8f}")
    ratios = np.exp(-log_determinants(2 * scalar_mass(2.506), 2048))
    print(f"charged weight at x=2.506: {1 - (1 + multiplicities @ ratios) / 8:.8g}")
    doubled = log_determinants(scalar_mass(3.1), 2048)[0]
    print(f"odd weight at doubled x=1.55: {-math.expm1(-doubled) / 2:.8g}")


if __name__ == "__main__":
    compare_rules(Path(sys.argv[1]).read_text())
    for x in (1.55, 1.65, 1.75):
        v = 2 * scalar_mass(x)
        for panels in (1024, 2048):
            logs = log_determinants(v, panels)
            print(f"x={x} panels={panels} -log r={logs} 1-r={-np.expm1(-logs)}")
    check_crossings()
