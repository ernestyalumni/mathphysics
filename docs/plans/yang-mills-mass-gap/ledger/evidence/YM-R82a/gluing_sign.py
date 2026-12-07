"""Exact full physical trace sign test for the symmetric spatial gluing formula."""
from fractions import Fraction as Q
from itertools import product
from math import prod


def traces(n, weight, epsilon):
    # One boundary path, with a shared electric weight and optional one-sided
    # local interactions. Each layer carries a private independent two-state spin.
    z = [Q(0)]*3
    for path in product(range(2), repeat=n):
        boundary = prod(Q(1) if path[t] == path[(t+1) % n] else epsilon for t in range(n))
        # Private spins have unit total measure. Their local factors integrate
        # to one for boundary state 0 and to weight for boundary state 1.
        dressing = prod(weight if state else Q(1) for state in path)
        for layers in range(3):
            z[layers] += boundary*dressing**layers
    return z


def transfer_traces(n, weight, epsilon):
    out = []
    for layers in range(3):
        q = weight**layers
        # trace and determinant of K diag(1,q), similar to a positive matrix.
        a, b = 2, 1+q
        for _ in range(1, n):
            a, b = b, (1+q)*b-q*(1-epsilon**2)*a
        out.append(b)
    return out


for weight, positive in [(Q(1, 4), True), (Q(3, 4), False)]:
    epsilon = Q(1, 16)
    short, double = [traces(n, weight, epsilon) for n in (2, 4)]
    assert short == transfer_traces(2, weight, epsilon)
    assert double == transfer_traces(4, weight, epsilon)
    ratios = [a*a/b for a, b in zip(short, double)]
    observed = ratios[2]*ratios[0]/ratios[1]**2
    overlap = lambda z: z[2]*z[0]/z[1]**2
    assert observed == overlap(short)**2/overlap(double)
    assert (observed > 1) if positive else (observed < 1)
    print(f"weight={weight}, exp(gluing cost correction)={observed}, "
          f"sign={'positive' if positive else 'negative'}")
