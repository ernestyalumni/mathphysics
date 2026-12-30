"""Prepare arithmetic quadrature and reduce the registered cube comparison."""
from fractions import Fraction
import json
import math
from pathlib import Path
import struct
import sys

import numpy as np
from scipy.special import ive

K = 6
NODES = 6*K + 1
BETA = Fraction(11949, 5000)
PERIODS = (4, 6, 8, 12)
REFERENCE = {4: (1.04358826377, 1.04358826378),
             6: (1.00242682930, 1.00242682931),
             8: (1.00014188076, 1.00014188077),
             12: (1.00000048772, 1.00000048773)}
TOLERANCE = 2e-10


def walk_spectra(path):
    output = []
    with Path(path).open("rb") as stream:
        limit, = struct.unpack("<I", stream.read(4))
        if limit != 128:
            raise ValueError("expected the registered GPU1 archive")
        for degree in range(6*K+1):
            side = degree+1
            matrix = np.fromfile(stream, dtype="<c16", count=2*side*side)
            lifted = matrix.reshape(2, side, side)[1]
            output.append(np.linalg.eigvalsh((lifted+lifted.conj().T)/2))
    return output


def prepare(matrices, path):
    spectra = walk_spectra(matrices)
    theta = np.pi*np.arange(1, NODES+1)/(NODES+1)
    char = np.sin(theta[:, None]*np.arange(1, 6*K+2))/np.sin(theta[:, None])
    haar = 2*np.sin(theta)**2/(NODES+1)
    eigen = ive(np.arange(1, K+2), float(BETA))/ive(1, float(BETA))
    with Path(path).open("wb") as stream:
        stream.write(struct.pack("<II", NODES, 16*len(PERIODS)))
        for h in PERIODS:
            b = eigen**h
            half = char[:, :K+1]
            positive = (half*b) @ half.T
            twist = positive*((half*b*(-1)**np.arange(K+1)) @ half.T)
            ordinary = positive**2
            extra_weights = haar*(char @ np.array([np.sum(v**(2*h)) for v in spectra]))
            for weights in (haar, extra_weights):
                for mask in range(8):
                    for axis in range(3):
                        edge = twist if (mask >> axis) & 1 else ordinary
                        stream.write(np.asarray(edge, dtype="<f8").tobytes())
                    stream.write(np.asarray(weights, dtype="<f8").tobytes())


def raw_ceiling(h):
    # Exact rational majorant, including every label above the GPU cap.
    weights = [(k+1)**2*((BETA/2)**k/math.factorial(k+1))**h for k in range(K+3)]
    prefix = sum(weights[:K+1])
    tail = weights[K+1]/(1-weights[K+2]/weights[K+1])
    omitted = sum(math.comb(24, j)*prefix**(24-j)*tail**j for j in range(1, 25))
    return (prefix+tail)**24, omitted


def reduce(path):
    twists = np.loadtxt(path).reshape(len(PERIODS), 2, 8)
    signs = np.array([[(-1)**((i & j).bit_count()) for j in range(8)]
                      for i in range(8)], dtype=float)
    sectors = twists @ signs / 8
    if np.max(np.abs(sectors @ signs-twists)) > TOLERANCE:
        raise ValueError("twist inversion failed")
    output = {}
    for index, h in enumerate(PERIODS):
        haar, smooth = sectors[index]
        difference = smooth-haar
        raw, tail = raw_ceiling(h)
        upper = float(raw*Fraction(5, 9)**h)
        if np.min(difference) < -TOLERANCE or sum(difference) > upper+TOLERANCE:
            raise ValueError(f"sector arithmetic discrepancy exceeded its bound at h={h}")
        lo, hi = REFERENCE[h]
        if sum(haar) > hi+TOLERANCE or sum(haar)+float(tail) < lo-TOLERANCE:
            raise ValueError(f"C2 archive incompatible at h={h}")
        output[str(h)] = {"haar": float(sum(haar)), "smooth": float(sum(smooth)),
                          "sector_haar": haar.tolist(), "sector_smooth": smooth.tolist(),
                          "retained_excess": float(sum(difference)),
                          "raw_tail_upper": float(tail),
                          "tail_excess_upper": float(tail*Fraction(5, 9)**h),
                          "whole_raw_based_excess_upper": upper}
    if output["4"]["retained_excess"] <= 1e-8:
        raise ValueError("registered h=4 excess prediction failed")
    if sectors[0, 0, 1] <= TOLERANCE:
        raise ValueError("missing-x-sector mutation survived")
    for h in (4, 6):
        row = output[str(h)]
        twice = output[str(2*h)]
        for law in ("haar", "smooth"):
            purity = twice[law] / row[law]**2
            if (purity >= math.exp(-1/45)) != (h == 6):
                raise ValueError(f"purity decision changed for {law} at h={h}")
            row[f"{law}_finite_purity"] = purity
    print(json.dumps({"beta": str(BETA), "missing_x_mutation_rejected": True,
                      "records": output}, indent=2, allow_nan=False))


if __name__ == "__main__":
    if sys.argv[1] == "prepare":
        prepare(*sys.argv[2:])
    elif sys.argv[1] == "reduce":
        reduce(sys.argv[2])
    else:
        raise SystemExit("expected prepare or reduce")
