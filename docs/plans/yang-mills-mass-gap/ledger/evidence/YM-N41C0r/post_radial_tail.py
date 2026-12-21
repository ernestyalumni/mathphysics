#!/usr/bin/env python3
"""N41 C0r post-radial positive tensor allowance, exact outward endpoints."""

import argparse
import csv
from fractions import Fraction as F
from itertools import product
from math import factorial, isqrt
from pathlib import Path

N = 10
D = N + 1
Q = 2**80
X = F(11949, 10000)
LABELS = tuple(product(range(D), repeat=3))
CAPS = (1, 2, 3, 4, 5)
C0 = {2: F("0.797456"), 3: F("0.051205"),
      4: F("0.002262"), 5: F("0.000072745")}
HEADER = (
    "K", "BTT_lo", "BTT_hi", "BTR_lo", "BTR_hi", "Ball_lo", "Ball_hi",
    "eta_pair_hi", "mT_hi", "mL_hi", "eta_Z_hi", "Htail_hi", "Hfull_hi",
    "joined_row_hi", "e0_charge_hi", "e_charge_hi", "u_charge_hi",
    "w0_charge_hi", "w_charge_hi", "budget_le_0.01", "c0_improved",
)


def coefficient_series(n):
    term = X**n / factorial(n+1)
    lower = term
    for k in range(1, 49):
        term *= X*X / (k*(k+n+1))
        lower += term
    first = term*X*X / (49*(50+n))
    ratio = X*X / (50*(51+n))
    assert 0 <= ratio < 1
    return lower, lower + first/(1-ratio)


def grid_units(value, upper):
    scaled = value*Q
    if upper:
        return -(-scaled.numerator//scaled.denominator)
    return scaled.numerator//scaled.denominator


def sqrt_units(value, upper):
    assert value >= 0
    scaled = value*Q*Q
    root = isqrt(scaled.numerator//scaled.denominator)
    if upper and root*root*scaled.denominator < scaled.numerator:
        root += 1
    return root


def coefficients():
    d_lo, d_hi = coefficient_series(0)
    endpoints = [(Q, Q)]
    for n in range(1, 2*N+1):
        lo, hi = coefficient_series(n)
        endpoints.append((grid_units(lo/d_hi, False),
                          grid_units(hi/d_lo, True)))
    assert all(0 <= lo <= hi <= Q for lo, hi in endpoints)
    return endpoints


def fusion(n, m):
    return range(abs(n-m), n+m+1, 2)


def axis_contract(vector, gram, axis):
    """One exact integer contraction along a single axis."""
    stride = D**(2-axis)
    block_size = D*stride
    result = [0]*len(vector)
    for block in range(0, len(vector), block_size):
        for offset in range(stride):
            values = [vector[block+offset+j*stride] for j in range(D)]
            for i, row in enumerate(gram):
                result[block+offset+i*stride] = sum(
                    a*b for a, b in zip(row, values))
    return result


def transform(vector, gram):
    result = vector
    for axis in range(3):
        result = axis_contract(result, gram, axis)
    return result


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def endpoint(coef, upper):
    c = [F(n, Q) for n in coef]
    w = [(n+1)*c[n]**2 for n in range(D)]
    G, R = [], []
    for n in range(D):
        G_row, R_row = [], []
        for m in range(D):
            indices = fusion(n, m)
            assert sum(j+1 for j in indices) == (n+1)*(m+1)
            G_row.append(sum((j+1)*coef[j] for j in indices))
            R_row.append(sum((j+1)*c[j]**2 for j in indices)/((n+1)*(m+1)))
        G.append(G_row)
        R.append(R_row)
        assert G_row[0] == (n+1)*coef[n]
        assert R_row[0] == c[n]**2
    gamma = [
        sqrt_units((w[a]*w[b]*w[c_])**2*R[a][c_]*R[b][c_], upper)
        for a, b, c_ in LABELS
    ]
    mean_weights = [G[0][a]*G[0][b]*G[0][c_] for a, b, c_ in LABELS]
    ball = dot(gamma, transform(gamma, G))
    mean_all = dot(gamma, mean_weights)
    tables = {}
    for cap in CAPS:
        kept = [value if max(label) <= cap else 0
                for label, value in zip(LABELS, gamma)]
        tail = [value-kept_value for value, kept_value in zip(gamma, kept)]
        tk = transform(kept, G)
        tt = transform(tail, G)
        brr, btt, btr = dot(kept, tk), dot(tail, tt), dot(tail, tk)
        assert btr == dot(kept, tt)
        assert ball == btt+2*btr+brr
        mean_t, mean_k = dot(tail, mean_weights), dot(kept, mean_weights)
        assert mean_all == mean_t+mean_k
        tables[cap] = {
            "btt": F(btt, Q**5), "btr": F(btr, Q**5), "all": F(ball, Q**5),
            "mean_t": F(mean_t, Q**4), "mean_k": F(mean_k, Q**4),
        }
    return tables


def omitted_bounds(coef):
    c = [F(n, Q) for n in coef]
    w = [(n+1)*c[n]**2 for n in range(D)]
    v = [w[n]*(n+1)*c[n] for n in range(D)]
    first = N+1
    ratio_w = X**2/((N+2)*(N+3))
    ratio_g = X/(2*N+2)
    ratio_m = X**3/((N+2)**2*(N+3))
    assert all(0 <= r < 1 for r in (ratio_w, ratio_g, ratio_m))
    u_w = (N+2)*(X**first/factorial(N+2))**2/(1-ratio_w)
    u_g = X**(2*N+1)/factorial(2*N+1)/(1-ratio_g)
    u_m = (N+2)**2*(X**first/factorial(N+2))**3/(1-ratio_m)
    W = sum(w)+u_w
    G_star = sum((r+1)*c[r] for r in range(2*N+1))+u_g
    W_m = sum(v)+u_m
    O6 = 6*u_w*W**5*G_star**3
    Om = 3*u_m*W_m**2
    O3 = {k: 3*u_w*W**2*sum(w[:k+1])**3*G_star**3 for k in CAPS}
    return O6, O3, Om


def rows():
    coef = coefficients()
    lo = endpoint([a for a, _ in coef], False)
    hi = endpoint([b for _, b in coef], True)
    O6, O3, Om = omitted_bounds([b for _, b in coef])
    previous_eta = previous_m = None
    for k in CAPS:
        l, h = lo[k], hi[k]
        assert all(l[key] <= h[key] for key in l)
        BTT = h["btt"] + O6
        BTR = h["btr"] + O3[k]
        Ball = h["all"] + O6
        eta_pair = 2*h["btr"] + h["btt"] + O6
        mT, mL = h["mean_t"]+Om, h["mean_k"]
        eta_Z = 2*mT*mL+mT*mT
        Htail = F(sqrt_units(BTT, True), Q)
        Hfull = F(sqrt_units(Ball, True), Q)
        joined = 2*Htail*Hfull
        den = F(14, 25)**2
        dM2 = mT*(F(72, 25)+mT)
        e0 = (eta_pair+(1+F(45, 1000))*dM2)/den
        e = (eta_pair+(1+F(9, 100))*dM2)/den
        u = (eta_Z+(1+F(5, 100))*dM2)/den
        w0 = (2*eta_pair+eta_Z+(1-F(7, 100))*dM2)/den
        w = (2*eta_pair+eta_Z+(1-F(22, 100))*dM2)/den
        budget = int(max(e0, e, u, w0, w) <= F(1, 100))
        improvement = int(max(eta_pair, joined) < C0[k]) if k in C0 else ""
        if previous_eta is not None:
            assert eta_pair <= previous_eta and mT <= previous_m
        previous_eta, previous_m = eta_pair, mT
        yield (k, l["btt"], BTT, l["btr"], BTR, l["all"], Ball,
               eta_pair, mT, mL, eta_Z, Htail, Hfull, joined,
               e0, e, u, w0, w, budget, improvement)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    args = parser.parse_args()
    with args.csv.open("x", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(HEADER)
        for row in rows():
            writer.writerow(row)
    print("Five positive directed post-radial tail rows; exact fusion and "
          "partition controls pass.")


if __name__ == "__main__":
    main()
