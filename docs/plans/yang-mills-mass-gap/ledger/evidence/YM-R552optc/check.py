#!/usr/bin/env python3
"""Exact reducer for the registered parabolic full-cube certificate."""
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import prod

COSINE = Fraction(381, 500)
CASES = (
    (14, Fraction(221, 10)),
    (15, Fraction(223, 10)),
    (16, Fraction(112, 5)),
)
SIGNS = tuple(product((-1, 1), repeat=4))
SUBSETS = tuple(product((0, 1), repeat=4))


def sign_product(signs, subset):
    return prod(sign for sign, selected in zip(signs, subset) if selected)


def check_case(radius, multiplier):
    side = radius - 1
    profile = [z * (radius - z) for z in range(1, radius)]
    norm = sum(value**2 for value in profile)
    correlations = [
        Fraction(sum(u * v for u, v in zip(profile, profile[lag:])), norm)
        for lag in range(side)
    ]
    delta = Fraction(5, radius**2 + 1)
    c = correlations[1]
    budget = multiplier * delta
    assert c == 1 - delta
    assert correlations[0] == 1
    assert all(correlations[j] >= correlations[j + 1] >= 0
               for j in range(side - 1))
    for j, correlation in enumerate(correlations):
        reduced_loss = (
            j**2
            - Fraction(j * (j**2 - 1) * radius, radius**2 - 1)
            + Fraction(j * (j**4 - 1), 5 * radius * (radius**2 - 1))
        )
        assert 1 - correlation == delta * reduced_loss

    moments = [budget] + [
        (1 - c**s) / COSINE**s for s in range(1, 5)
    ]
    masses = {
        signs: sum(moments[sum(subset)] * sign_product(signs, subset)
                   for subset in SUBSETS) / 16
        for signs in SIGNS
    }
    for signs, mass in masses.items():
        assert mass >= 0, (radius, signs, mass)
    for subset in SUBSETS:
        measured = sum(mass * sign_product(signs, subset)
                       for signs, mass in masses.items())
        assert measured == moments[sum(subset)], (radius, subset, measured)

    chebyshev = [Fraction(1), COSINE]
    while len(chebyshev) < side:
        chebyshev.append(2 * COSINE * chebyshev[-1] - chebyshev[-2])

    minimum_slack = None
    minimizing_offset = None
    adjacent_count = 0
    far_count = 0
    for offset in combinations_with_replacement(range(side), 4):
        largest = offset[-1]
        if largest == 0:
            continue
        parity = sum(lag % 2 for lag in offset)
        fourier_moment = moments[parity] * prod(
            chebyshev[lag] for lag in offset
        )
        correlation = prod(correlations[lag] for lag in offset)
        slack = 1 - correlation - fourier_moment
        if largest == 1:
            assert slack == 0, (radius, offset, slack)
            adjacent_count += 1
        else:
            assert slack >= 0, (radius, offset, slack)
            far_count += 1
            if minimum_slack is None or slack < minimum_slack:
                minimum_slack = slack
                minimizing_offset = offset

    # Outside this finite set the autocorrelation is zero. Positivity
    # of the finite angular measure bounds every omitted moment by B.
    assert 0 <= budget < 1
    kappa = Fraction(sum(profile)**2, side * norm)**4
    assert kappa == Fraction(5 * radius * (radius + 1),
                             6 * (radius**2 + 1))**4
    threshold = budget / kappa
    assert threshold < 1
    if radius == 14:
        assert threshold < Fraction(901, 1000)

    values = (
        radius, adjacent_count, far_count, min(masses.values()),
        minimum_slack, ",".join(str(j) for j in minimizing_offset),
        threshold,
    )
    print("\t".join(str(value) for value in values))


if __name__ == "__main__":
    print("R\tadjacent_orbits\tfar_orbits\tmin_mass\tmin_far_slack"
          "\tminimizer\tthreshold")
    for case in CASES:
        check_case(*case)
