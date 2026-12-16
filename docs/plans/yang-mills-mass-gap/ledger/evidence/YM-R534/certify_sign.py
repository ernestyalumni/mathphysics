"""Exact constant coefficient and interval gate for a verified Laurent preinverse."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
import json

import numpy as np

import jet_stencil as js
import verify_primary as primary
import verify_weighted as weighted
from geometry import add


def scale_jet(offset, order):
    r = offset[0]
    return (1, r, r*(r-1)//2)[order]


def integral_dot(a, b):
    answer = 0
    for offset, left in a.items():
        right = b.get(tuple(-r for r in offset))
        if right is not None:
            answer += int(np.sum(left*right.T, dtype=object))
    return answer


def linear_trace(p, stencil):
    answer = 0
    for offset, entries in stencil.items():
        inverse = p.get(tuple(-r for r in offset))
        if inverse is None:
            continue
        answer += sum(int(inverse[j, i])*value for i, j, value in entries)
    return answer


def multiply_stencil(p, series, dim, plus):
    """Matrix-polynomial product, using the finite right stencil sparsity."""
    out = [defaultdict(lambda: np.zeros((dim, dim), dtype=object)) for _ in range(3)]
    for offset, block in p.items():
        for degree, stencil in enumerate(series):
            for other, entries in stencil.items():
                dest = add(offset, other)
                if plus:
                    for k in range(3-degree):
                        factor = scale_jet(offset, k)
                        if not factor:
                            continue
                        target = out[k+degree][dest]
                        for i, j, value in entries:
                            target[:, j] += (value*factor)*block[:, i]
                else:
                    target = out[degree][dest]
                    for i, j, value in entries:
                        target[:, j] += value*block[:, i]
    return out


def sparse_norm(stencil, dim, weights):
    if weights is None:
        return js.norm(stencil, dim)
    rows = [Q(0)]*dim
    for (_, i, j), value in stencil.items():
        rows[i] += abs(value)*weights[j]
    return max(value/weight for value, weight in zip(rows, weights))


def calculate(path, weight_path):
    dim, bits, d, p = primary.load(path)
    divisor = 2**bits
    e = primary.residual(d, p, dim, bits)
    weights = None
    if weight_path is None:
        radii = [Q(primary.norm_rows(e, j, dim), divisor) for j in range(3)]
        norms = [Q(primary.norm_rows(p, j, dim), divisor) for j in range(3)]
    else:
        receipt = json.loads(Path(weight_path).read_text(encoding="utf-8"))
        if receipt["receipt"] != Path(path).name:
            raise ArithmeticError("weighted receipt has the wrong candidate name")
        weights = receipt["weights"]
        if (len(weights) != dim or any(type(x) is not int or x <= 0 for x in weights)):
            raise ArithmeticError("invalid diagonal weights")
        radii = [weighted.exact_weighted_primary(e, weights, divisor, j) for j in range(3)]
        if [str(r) for r in radii] != receipt["radii"]:
            raise ArithmeticError("recomputed weighted residual differs from its receipt")
        norms = [weighted.exact_weighted_primary(p, weights, divisor, j) for j in range(3)]
    r0, r1, r2 = radii
    if r0 >= 1:
        return {"receipt": Path(path).name, "status": "STOP", "radii": list(map(str, radii))}

    disk_classical, disk_total = js.disk_control()
    source_dim, z, m, adjoint, classical = js.local_stencils(4)
    if source_dim != dim:
        raise ArithmeticError("source stencil and candidate dimensions differ")
    adenom, a = js.integral_coefficients(m)
    bdenom, b = js.integral_coefficients(adjoint)
    zdenom, zn = js.integral_coefficients(z)
    matrices = {r: block.astype(object) for r, block in p.items()}
    left = multiply_stencil(matrices, a, dim, True)
    right = multiply_stencil(matrices, b, dim, False)
    integrated = [
        Q(linear_trace(matrices, zn[k]), divisor*zdenom)
        - Q(sum(integral_dot(left[j], right[k-j]) for j in range(k+1)),
            divisor*divisor*adenom*bdenom)
        for k in range(3)
    ]
    signed = -integrated[2]

    b0 = r0/(1-r0)
    b1 = r1/(1-r0)**2
    b2 = r2/(1-r0)**2+r1*r1/(1-r0)**3
    inv = (b0, b1, b2)
    errors = [sum(norms[j]*inv[k-j] for j in range(k+1)) for k in range(3)]
    a_norm = [sparse_norm(stencil, dim, weights) for stencil in m]
    b_norm = [sparse_norm(stencil, dim, weights) for stencil in adjoint]
    z_norm = sparse_norm(z[2], dim, weights)
    g0 = norms[0]/(1-r0)
    phase_error = sum(
        (errors[i]*g0+norms[i]*errors[0])*a_norm[j]*b_norm[2-i-j]
        for i in range(3) for j in range(3-i)
    )
    bound = dim*(errors[0]*z_norm+phase_error)
    return {
        "receipt": Path(path).name,
        "status": "CERTIFIED_NEGATIVE" if signed+bound < 0 else "SIGN_UNRESOLVED",
        "signed_exact": str(signed),
        "bound_exact": str(bound),
        "signed_decimal": float(signed),
        "bound_decimal": float(bound),
        "integrated_u_jet": [str(v) for v in integrated],
        "external_classical_jet": [str(v) for v in classical],
        "disk_classical_jet": [str(v) for v in disk_classical],
        "disk_determinant_jet": [str(v) for v in disk_total],
        "radii": list(map(str, radii)),
        "p_norms": list(map(str, norms)),
        "inverse_error_norms": list(map(str, errors)),
        "stencil_norms": [str(z_norm), *map(str, a_norm+b_norm)],
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("receipt")
    parser.add_argument("--weights")
    args = parser.parse_args()
    print(json.dumps(calculate(args.receipt, args.weights), sort_keys=True))
