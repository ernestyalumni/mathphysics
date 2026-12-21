#!/usr/bin/env python3
"""Exact side-nine arithmetic check, frozen before execution."""
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import prod

RADIUS = 10
SIDE = RADIUS - 1
COSINE = Fraction(147, 200)
SCALE = Fraction(22, 25)
BUDGET = Fraction(107, 200)
SIGNS = tuple(product((-1, 1), repeat=4))
SUBSETS = tuple(product((0, 1), repeat=4))


def sign_product(signs, subset):
    return prod(sign for sign, selected in zip(signs, subset) if selected)


def check():
    profile = [z * (RADIUS - z) for z in range(1, RADIUS)]
    norm = sum(value**2 for value in profile)
    correlations = [
        Fraction(sum(u * v for u, v in zip(profile, profile[lag:])), norm)
        for lag in range(SIDE)
    ]
    c = correlations[1]
    delta = 1 - c
    assert c == Fraction(96, 101)
    assert delta == Fraction(5, 101)
    for j, correlation in enumerate(correlations):
        loss = (
            j**2
            - Fraction(j * (j**2 - 1) * RADIUS, RADIUS**2 - 1)
            + Fraction(j * (j**4 - 1),
                       5 * RADIUS * (RADIUS**2 - 1))
        )
        assert 1 - correlation == delta * loss

    moments = [BUDGET] + [
        (SCALE - c**s) / COSINE**s for s in range(1, 5)
    ]
    masses = {
        signs: sum(moments[sum(subset)] * sign_product(signs, subset)
                   for subset in SUBSETS) / 16
        for signs in SIGNS
    }
    for signs, mass in masses.items():
        assert mass >= 0, (signs, mass)
    for subset in SUBSETS:
        measured = sum(mass * sign_product(signs, subset)
                       for signs, mass in masses.items())
        assert measured == moments[sum(subset)], (subset, measured)

    chebyshev = [Fraction(1), COSINE]
    while len(chebyshev) < SIDE:
        chebyshev.append(2 * COSINE * chebyshev[-1] - chebyshev[-2])

    minimum_slack = None
    minimizing_offset = None
    adjacent_count = 0
    far_count = 0
    for offset in combinations_with_replacement(range(SIDE), 4):
        largest = offset[-1]
        if largest == 0:
            continue
        parity = sum(lag % 2 for lag in offset)
        fourier_moment = moments[parity] * prod(
            chebyshev[lag] for lag in offset
        )
        correlation = prod(correlations[lag] for lag in offset)
        slack = SCALE - correlation - fourier_moment
        if largest == 1:
            assert slack == 0, (offset, slack)
            adjacent_count += 1
        else:
            assert slack >= 0, (offset, slack)
            far_count += 1
            if minimum_slack is None or slack < minimum_slack:
                minimum_slack = slack
                minimizing_offset = offset

    # Beyond the support of C the positive Fourier measure gives
    # |b_d| <= B, so all omitted slack is positive.
    assert 0 <= BUDGET < SCALE
    kappa = Fraction(sum(profile)**2, SIDE * norm)**4
    assert kappa == Fraction(275, 303)**4
    threshold = (BUDGET + 1 - SCALE) / kappa
    assert threshold < Fraction(97, 100)
    values = (
        RADIUS, adjacent_count, far_count, min(masses.values()),
        minimum_slack, ",".join(str(j) for j in minimizing_offset),
        threshold,
    )
    print("R\tadjacent_orbits\tfar_orbits\tmin_mass\tmin_far_slack"
          "\tminimizer\tthreshold")
    print("\t".join(str(value) for value in values))


if __name__ == "__main__":
    check()
