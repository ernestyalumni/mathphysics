#!/usr/bin/env python3
"""Exact conservative downstream sizes for DS4b endpoints."""
from fractions import Fraction as F
from pathlib import Path
from refined_search import refined_parameters


def exp_upper(x):
    assert 0 <= x <= 1
    return 1 + x + x*x


def ceil(x):
    return (x.numerator + x.denominator - 1) // x.denominator


def comparison(beta, alpha, zeta, field, ell):
    t = beta / 4
    injection = zeta * max(alpha, 18 * field)
    e = exp_upper(ell)
    e2 = exp_upper(2 * ell)
    theta = alpha * e2
    assert theta < 1
    return (1 + 6 * t * e) * injection * e2 / (1 - theta) + 6 * t * e


def find_collar(K, q):
    lo, hi = 0, 1
    while K * q**(hi-1) > F(1, 100):
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if K * q**(mid-1) <= F(1, 100):
            hi = mid
        else:
            lo = mid
    return hi


def exact_upper_from_output(name, endpoint):
    lines = Path(__file__).with_name("output-refined.txt").read_text().splitlines()
    for i, line in enumerate(lines):
        if line.startswith(name + " " + endpoint + " "):
            fraction = line.split("exact upper ", 1)[1].split(" ", 1)[0]
            if name.startswith("universal"):
                return F(fraction), 1
            weights = [
                int(item.split("=")[1])
                for item in lines[i+2].strip().removeprefix("weights ").split(",")
            ]
            return F(fraction), F(max(weights), min(weights))
    raise ValueError("endpoint record not found")


def run(name, endpoint, alpha, zeta, ell):
    actual_alpha, actual_zeta = exact_upper_from_output(name, endpoint)
    assert actual_alpha < alpha and actual_zeta <= zeta
    beta = F(endpoint)
    field = max(refined_parameters(beta)[0])
    K0 = comparison(beta, alpha, zeta, field, F(0))
    K = comparison(beta, alpha, zeta, field, ell)
    q = 1 / (1 + ell)
    cubic = (1 + 4*q + q*q)/(1-q)**4 - 1
    layer = 2*K*exp_upper(3*ell/2)/(1-q)**2
    tail_threshold = 640*K*exp_upper(ell/2)*cubic
    j = find_collar(K, q)
    N = ceil(max(F(30), 36*K0, tail_threshold, layer+2*j-1+80000*j))
    N += N % 2
    assert N >= 30 and N >= 36*K0 and N >= tail_threshold
    assert K*q**(j-1) <= F(1, 100)
    cf = 1/(1-K0*(F(18, N)-F(3, N*N)))
    ratio = F(2*N+3, N)**4 + 80*K*exp_upper(ell/2)*F((N+2)**3, N**4)*cubic
    delta = F(8*j)/(N-2*j+1-layer)
    assert cf <= 2 and ratio <= 21 and delta <= F(1, 10000)
    assert F(1, 2500)*cf*ratio < F(13, 100)**2
    print(
        name, endpoint, "alpha upper", float(alpha),
        "zeta upper", float(zeta), "direct T upper", float(field),
        "ell", float(ell),
    )
    print(
        "K0 upper", float(K0), "Kell upper", float(K),
        "Sell upper", float(layer), "R-tail threshold", float(tail_threshold),
        "j", j, "certified N", N,
    )
    print(
        "Cf upper", float(cf), "R/N^4 upper", float(ratio),
        "delta upper", float(delta), "epsilon<=.01, eta<.13", flush=True,
    )


if __name__ == "__main__":
    run("universal-refined", ".32", F(983, 1000), F(1), F(1, 200))
    run("W4F-refined", ".37", F(965, 1000), F(27, 20), F(3, 250))
