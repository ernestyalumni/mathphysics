#!/usr/bin/env python3
"""Exact tighter split threshold using capped shell correlation."""
from fractions import Fraction as F
from split_sizes import comparison, ceil, find_collar, exact_upper_from_output
from refined_search import refined_parameters


def power_threshold(K, q, target):
    if K <= target:
        return 0
    lo, hi = 0, 1
    while K*q**hi > target:
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if K*q**mid <= target:
            hi = mid
        else:
            lo = mid
    return hi


def run(name, endpoint, alpha, zeta, ell):
    actual_alpha, actual_zeta = exact_upper_from_output(name, endpoint)
    assert actual_alpha < alpha and actual_zeta <= zeta
    beta = F(endpoint)
    field = max(refined_parameters(beta)[0])
    K0 = comparison(beta, alpha, zeta, field, F(0))
    K = comparison(beta, alpha, zeta, field, ell)
    q = 1/(1+ell)
    r0 = 1+power_threshold(K,q,F(1))
    s_star = 4+power_threshold(K,q,ell)
    S0 = q/(1-q)
    S1 = q/(1-q)**2
    S2 = q*(1+q)/(1-q)**3
    S3 = q*(1+4*q+q*q)/(1-q)**4
    deficit = s_star-1+2*ell*S1
    j = find_collar(K,q)

    def ratio(N):
        radius = N+1+r0
        near = (2*radius+1)**4
        far = 80*(radius**3*S0+3*radius**2*S1+3*radius*S2+S3)
        return (near+far)/(N**4)

    k = ceil(max(F(30),198*K0,deficit+2*j-1+8*j/F(19,100)**2)/2)
    if ratio(2*k)>18:
        lo, hi = k, 2*k
        while ratio(2*hi)>18:
            hi *= 2
        while hi-lo>1:
            mid=(lo+hi)//2
            if ratio(2*mid)<=18:
                hi=mid
            else:
                lo=mid
        k=hi
    N=2*k
    cf = 1/(1-K0*(F(18,N)-F(3,N*N)))
    delta = F(8*j)/(N-2*j+1-deficit)
    row_ratio = ratio(N)
    assert K*q**(r0-1)<=1 and K*q**(s_star-4)<=ell
    assert K*q**(j-1)<=F(1,100)
    assert cf <= F(11,10) and row_ratio<=18 and delta<=F(19,100)**2
    assert F(1,25)*cf*row_ratio<=F(792,1000)
    print(name, endpoint, "ell", float(ell), "near radius", r0,
          "layer restart", s_star, "deficit", float(deficit), "j", j,
          "certified even N", N)
    print("Cf upper", float(cf), "R/N^4 upper", float(row_ratio),
          "delta upper", float(delta), "epsilon<=.01, eta<.9", flush=True)


if __name__ == "__main__":
    run("universal-refined",".32",F(983,1000),F(1),F(1,200))
    run("W4F-refined",".37",F(965,1000),F(27,20),F(3,250))
