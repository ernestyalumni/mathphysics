"""Finite SU(2) transfer, geometric, and heat-envelope controls for YM-G03d."""
from itertools import combinations, product
from math import exp, factorial, log, log1p
import numpy as np


def bessel(order, beta):
    term = (beta / 2) ** order / factorial(order)
    value = term
    for k in range(1, 160):
        term *= (beta / 2) ** 2 / (k * (order + k))
        value += term
        if term < 1e-16 * value:
            break
    return value


def bounds(beta):
    z1 = 2 * bessel(1, beta) / beta
    r = bessel(2, beta) / bessel(1, beta)
    a = log(z1) / (13 * beta)
    g = 4 * r ** 4 * a ** 2 / 117
    t = log(64 / g)
    tail = sum(d * d * exp(-t * (d * d - 1) / 3) for d in range(2, 32))
    q = exp(-t)
    envelope = q * (4 - 3 * q + q * q) / (1 - q) ** 3
    assert tail <= envelope and log1p(envelope) <= g / 2
    return g / (2 * t)


def packing(side):
    faces = []
    for vertex in product(range(side), repeat=3):
        for i, j in combinations(range(3), 2):
            vi, vj = list(vertex), list(vertex)
            vi[i] = (vi[i] + 1) % side
            vj[j] = (vj[j] + 1) % side
            faces.append({(vertex, i), (vertex, j), (tuple(vi), j), (tuple(vj), i)})
    incident = {}
    for index, face in enumerate(faces):
        for edge in face:
            incident.setdefault(edge, set()).add(index)
    covered, selected = set(), 0
    for index, face in enumerate(faces):
        overlap = set.union(*(incident[e] for e in face))
        assert len(overlap) == 13
        if index not in covered:
            selected += 1
            covered.update(overlap)
    assert len(covered) == 3 * side ** 3 and 13 * selected >= len(covered)
    return selected


def square(beta, duration, cutoff):
    dimensions = np.arange(1, cutoff + 1)
    casimir = (dimensions ** 2 - 1) / 3
    r = np.array([bessel(int(d), beta) / bessel(1, beta) for d in dimensions])
    angles = (np.arange(512) + 0.5) * np.pi / 512
    sines = np.sin(dimensions[:, None] * angles[None, :])
    magnetic = ((sines * np.exp(beta * np.cos(angles))) @ sines.T) * (2 / 512)
    formula = np.array([[bessel(abs(int(d - e)), beta) - bessel(int(d + e), beta)
                         for e in dimensions] for d in dimensions])
    assert np.max(np.abs(magnetic - formula)) < 3e-12
    transfer = r[:, None] ** 2 * magnetic * r[None, :] ** 2
    thermal = np.linalg.matrix_power(transfer, duration)
    probabilities = np.diag(thermal) / np.trace(thermal)
    expected = float(probabilities @ casimir)

    # Exact class-averaged single-edge rotation, using the magnetic weights
    # d-1, d-3, ..., 1-d to avoid subtracting two nearby partition sums.
    angle = 1e-4
    defect = np.array([np.mean(2 * np.sin(np.arange(1 - d, d, 2) * angle / 2) ** 2)
                       for d in dimensions])
    rotated = float(2 * probabilities @ defect / angle ** 2)

    # All four edges of a square carry d. Finite-difference the full heat trace.
    def log_trace(s):
        half = np.exp(2 * s * casimir)
        matrix = half[:, None] * transfer * half[None, :]
        return log(float(np.trace(np.linalg.matrix_power(matrix, duration))))

    step = 2e-5
    secant = ((3 * log_trace(0) - 4 * log_trace(-step) + log_trace(-2 * step))
              / (2 * step * 4 * duration))
    assert abs(rotated - expected) < 1e-8
    assert abs(secant - expected) < 2e-8
    return expected, rotated, secant


for side in (3, 4, 5, 6, 7, 8):
    print(f"L={side} square packing {packing(side)} among {3 * side ** 3} faces")

for beta in (0.5, 1.5, 4.0):
    for duration in (3, 8):
        results = square(beta, duration, 18)
        smaller = square(beta, duration, 14)
        assert abs(results[0] - smaller[0]) < 1e-12
        print(f"open square beta={beta} n={duration} single-link curvature magnitude "
              f"{results[0]:.9g}, rotation {results[1]:.9g}, heat {results[2]:.9g}")
    print(f"cubic uniform floor beta={beta}: {bounds(beta):.10g}")
g_limit = 4 / (9 * 13 ** 3)
print(f"weak-bare-coupling limit of the floor: {g_limit / (2 * log(64 / g_limit)):.10g}")
