"""Independent character controls and electric trace reduction for walk.cu."""
from collections import Counter
from fractions import Fraction
from itertools import product
import json
import math
from pathlib import Path
import struct
import sys
import numpy as np
from scipy.special import ive

ROOT = math.sqrt(5) / 3
LIMIT = 8
PERIODS = (1, 2, 4, 6, 12)
COUPLINGS = (Fraction(3, 16), Fraction(1, 4), Fraction(11949, 5000))


def quaternion_product(a, b):
    w, x, y, z = a
    p, q, r, s = b
    return (w*p-x*q-y*r-z*s, w*q+x*p+y*s-z*r,
            w*r-x*s+y*p+z*q, w*s+x*r-y*q+z*p)


def character_moments():
    """Enumerate integer words, then use the scalar character recurrence."""
    generators = [(1, *(sign*2*(j == axis) for j in range(3)))
                  for axis in range(3) for sign in (-1, 1)]
    counts = Counter({(1, 0, 0, 0): 1})
    result = {}
    for power in (1, 2, 3):
        following = Counter()
        for word, multiplicity in counts.items():
            for g in generators:
                following[quaternion_product(word, g)] += multiplicity
        counts = following
        scalars = Counter()
        for word, multiplicity in counts.items():
            scalars[word[0]] += multiplicity
        x = np.fromiter(scalars, dtype=float) / math.sqrt(5**power)
        weights = np.fromiter(scalars.values(), dtype=float) / 6**power
        previous = np.zeros_like(x)
        current = np.ones_like(x)
        for degree in range(49):
            result[power, degree] = np.dot(weights, current) / (degree+1)
            previous, current = current, 2*x*current-previous
    return result


def read_matrices(path):
    with path.open("rb") as stream:
        maximum, = struct.unpack("<I", stream.read(4))
        if maximum != 128:
            raise ValueError("registered maximum degree is 128")
        for degree in range(maximum+1):
            side = degree+1
            data = np.fromfile(stream, dtype="<c16", count=2*side*side)
            yield degree, *data.reshape(2, side, side)
        if stream.read(1):
            raise ValueError("unexpected trailing matrix data")


def eigenvalues(matrix):
    return np.linalg.eigvalsh((matrix + matrix.T.conj()) / 2)


def check_walk(path):
    oracle = character_moments()
    max_defect = max_word_error = max_even_norm = 0.0
    spectra = {}
    for degree, six, lifted in read_matrices(path):
        for matrix in (six, lifted):
            defect = np.linalg.norm(matrix-matrix.T.conj(), ord=2)
            max_defect = max(max_defect, float(defect))
        six_eigen = eigenvalues(six)
        eigen = eigenvalues(lifted)
        spectra[degree] = eigen
        if degree == 0:
            if abs(eigen[0]-1) > 2e-11:
                raise ValueError("trivial block failed")
        elif degree % 2:
            if np.any(lifted != 0):
                raise ValueError("central lift failed on an odd degree")
            if degree == 1 and abs(max(abs(six_eigen))-1/math.sqrt(5)) > 2e-11:
                raise ValueError("missing-center witness failed")
        else:
            max_even_norm = max(max_even_norm, float(max(abs(eigen))))
        if degree <= 48:
            for p in (1, 2, 3):
                exact = oracle[p, degree]
                err = max(abs(np.mean(six_eigen**p)-exact),
                          abs(np.mean(eigen**p)-(exact if degree % 2 == 0 else 0)))
                max_word_error = max(max_word_error, float(err))
    if max_defect > 2e-11 or max_even_norm > ROOT+2e-11 or max_word_error > 2e-10:
        raise ValueError("matrix or independent word oracle comparison failed")
    if max(abs(eigenvalues(np.eye(3)))) <= ROOT+2e-11:
        raise ValueError("identity-rotation mutation survived")
    return spectra, {"max_even_norm": max_even_norm, "theory": ROOT,
                     "max_hermiticity_defect": max_defect,
                     "max_independent_word_error": max_word_error,
                     "identity_mutation_rejected": True,
                     "missing_center_mutation_rejected": True}


def coupled_multiplicities(labels):
    spins = Counter({0: 1})
    for k in labels:
        following = Counter()
        for a, multiplicity in spins.items():
            for b in range(k+1):
                for j in range(abs(a-b), a+b+1):
                    following[j] += multiplicity
        spins = following
    expected = math.prod((k+1)**2 for k in labels)
    if sum((2*j+1)*count for j, count in spins.items()) != expected:
        raise ValueError("Clebsch-Gordan dimension mismatch")
    return spins


def electric_rows(omit=None):
    rows = []
    for labels in product(range(LIMIT+1), repeat=3):
        mask = sum((k % 2) << i for i, k in enumerate(labels))
        if mask != omit:
            rows.append((mask, labels, coupled_multiplicities(labels)))
    for mask in range(8):
        expected = math.prod(sum((k+1)**2 for k in range(LIMIT+1) if k % 2 == (mask >> i)&1)
                             for i in range(3))
        observed = sum(sum((2*j+1)*m for j, m in spins.items())
                       for sector, labels, spins in rows if sector == mask)
        if observed != expected:
            raise ValueError("missing electric charge sector")
    return rows


def raw_tail(beta, h):
    """Exact rational upper bound on the omitted raw three-loop trace."""
    terms = [(k+1)**2 * ((beta/2)**k / math.factorial(k+1))**h
             for k in range(LIMIT+3)]
    prefix = sum(terms[:LIMIT+1])
    ratio = terms[LIMIT+2] / terms[LIMIT+1]
    if ratio >= 1:
        raise ValueError("factorial majorant does not decrease")
    tail = terms[LIMIT+1] / (1-ratio)
    return tail*(3*prefix**2+3*prefix*tail+tail**2)


def electric_traces(spectra):
    rows = electric_rows()
    try:
        electric_rows(omit=1)
    except ValueError as err:
        if str(err) != "missing electric charge sector":
            raise
    else:
        raise ValueError("missing-sector mutation survived")

    results = []
    top_spin = 3*LIMIT
    for beta in COUPLINGS:
        d = ive(np.arange(1, LIMIT+2), float(beta)) / ive(1, float(beta))
        for h in PERIODS:
            haar = np.zeros(8)
            raw = np.zeros(8)
            leak = np.zeros((3, 8))
            trace = np.array([
                [np.sum(spectra[2*j]**(2*k*h)) if j > 0 else 0.0
                 for j in range(top_spin+1)]
                for k in (1, 2, 3)])
            for mask, labels, spins in rows:
                weight = math.prod(float(d[k]) for k in labels)**h
                haar[mask] += weight*spins[0]
                raw[mask] += weight*math.prod((k+1)**2 for k in labels)
                for j, count in spins.items():
                    if j > 0:
                        leak[:, mask] += weight*count*trace[:, j]
            cap = np.array([ROOT**(2*k*h) for k in (1, 2, 3)])
            scale = np.maximum(raw, 1)
            if np.any(leak < -2e-11*scale) or np.any(
                    leak > cap[:, None]*(raw-haar)+2e-11*scale):
                raise ValueError("Gauss leakage exceeds the theoretical envelope")
            tail = raw_tail(beta, h)
            results.append({"beta": str(beta), "period": h,
                            "haar_by_sector": haar.tolist(),
                            "raw_by_sector": raw.tolist(),
                            "retained_leak_by_walk_and_sector": leak.tolist(),
                            "omitted_raw_analytic_bound": float(tail),
                            "omitted_leak_analytic_bounds":
                                [float(tail*Fraction(5, 9)**(k*h)) for k in (1, 2, 3)],
                            "retained_relative_excess":
                                (leak.sum(axis=1)/haar.sum()).tolist()})
    return results


def main():
    spectra, checks = check_walk(Path(sys.argv[1]))
    results = electric_traces(spectra)
    print(json.dumps({"cuda_and_cpu_controls": checks,
                      "missing_sector_mutation_rejected": True,
                      "all_sector_electric_controls": results}, indent=2))


if __name__ == "__main__":
    main()
